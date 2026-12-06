// Cross-platform live camera capture through an ffmpeg child process.
//
// ffmpeg opens the capture device (v4l2 on Linux, avfoundation on macOS, dshow on
// Windows) and writes raw RGB24 frames to a pipe. A worker thread drains the pipe
// continuously and keeps only the most recent frame, so that a slow consumer (e.g. a
// neural network running on the CPU) always gets a fresh frame instead of an old one
// queued in the pipe or in the driver buffers. The interface mirrors the Media
// Foundation camera of native_camera.cpp: open -> grab (RGB, optional crop) -> close.

#include <Rcpp.h>
#include <string>
#include <vector>
#include <thread>
#include <mutex>
#include <atomic>
#include <chrono>
#include <algorithm>
#include <cstring>
#include <cstdint>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#include <unistd.h>
#include <fcntl.h>
#include <signal.h>
#include <spawn.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <cerrno>
extern char **environ;
#endif

struct FfmpegCamera {
  int width = 0;
  int height = 0;
  size_t frame_bytes = 0;
  std::vector<unsigned char> latest;
  std::mutex frame_mutex;
  std::atomic<bool> running{false};
  std::atomic<bool> has_new_frame{false};
  std::atomic<bool> stream_ended{false};
  std::atomic<long long> frames_read{0};
  std::thread worker;
  bool closed = false;
#ifdef _WIN32
  HANDLE proc = NULL;
  HANDLE pipe_rd = NULL;
#else
  pid_t pid = -1;
  int pipe_fd = -1;
#endif

  // Reads exactly n bytes; false at end of stream or on error.
  bool read_exact(unsigned char* dst, size_t n) {
    size_t got = 0;
    while (got < n) {
#ifdef _WIN32
      DWORD chunk = 0;
      DWORD want = (DWORD)std::min<size_t>(n - got, (size_t)1 << 30);
      if (!ReadFile(pipe_rd, dst + got, want, &chunk, NULL) || chunk == 0) return false;
      got += (size_t)chunk;
#else
      ssize_t r = ::read(pipe_fd, dst + got, n - got);
      if (r < 0 && errno == EINTR) continue;
      if (r <= 0) return false;
      got += (size_t)r;
#endif
    }
    return true;
  }

  void kill_process() {
#ifdef _WIN32
    if (proc) TerminateProcess(proc, 0);
#else
    if (pid > 0) ::kill(pid, SIGTERM);
#endif
  }

  // The process is ended (and reaped) before joining the worker: its exit closes the
  // write end of the pipe, which unblocks the read in the worker.
  void close() {
    if (closed) return;
    closed = true;
    running = false;
    kill_process();
#ifdef _WIN32
    if (proc) WaitForSingleObject(proc, 2000);
    if (worker.joinable()) worker.join();
    if (proc) {
      CloseHandle(proc);
      proc = NULL;
    }
    if (pipe_rd) {
      CloseHandle(pipe_rd);
      pipe_rd = NULL;
    }
#else
    if (pid > 0) {
      int status = 0;
      // give ffmpeg up to 2 s to exit after SIGTERM, then force it
      for (int i = 0; i < 100; ++i) {
        pid_t r = waitpid(pid, &status, WNOHANG);
        if (r == pid || r < 0) { pid = -1; break; }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
      }
      if (pid > 0) {
        ::kill(pid, SIGKILL);
        waitpid(pid, &status, 0);
        pid = -1;
      }
    }
    if (worker.joinable()) worker.join();
    if (pipe_fd >= 0) {
      ::close(pipe_fd);
      pipe_fd = -1;
    }
#endif
  }

  ~FfmpegCamera() { close(); }
};

static void ffmpeg_camera_worker(FfmpegCamera* cam) {
  std::vector<unsigned char> back(cam->frame_bytes);
  while (cam->running) {
    if (!cam->read_exact(back.data(), cam->frame_bytes)) break;
    {
      std::lock_guard<std::mutex> lock(cam->frame_mutex);
      cam->latest.swap(back);
      cam->has_new_frame = true;
    }
    cam->frames_read++;
  }
  cam->stream_ended = true;
  cam->running = false;
}

static void ffmpeg_camera_finalizer(SEXP ptr) {
  FfmpegCamera* cam = (FfmpegCamera*)R_ExternalPtrAddr(ptr);
  if (cam) {
    delete cam;
    R_ClearExternalPtr(ptr);
  }
}

static FfmpegCamera* get_ffmpeg_camera(SEXP ptr) {
  if (TYPEOF(ptr) != EXTPTRSXP) Rcpp::stop("Invalid camera pointer.");
  return (FfmpegCamera*)R_ExternalPtrAddr(ptr);
}

#ifdef _WIN32
// Quotes one argument for CreateProcess (MSVC command-line rules).
static std::wstring quote_win_arg(const std::wstring& a) {
  if (!a.empty() && a.find_first_of(L" \t\"") == std::wstring::npos) return a;
  std::wstring out = L"\"";
  size_t bs = 0;
  for (wchar_t c : a) {
    if (c == L'\\') { bs++; continue; }
    if (c == L'"') { out.append(bs * 2 + 1, L'\\'); out.push_back(c); bs = 0; continue; }
    out.append(bs, L'\\'); bs = 0; out.push_back(c);
  }
  out.append(bs * 2, L'\\');
  out.push_back(L'"');
  return out;
}

static std::wstring utf8_to_wide(const std::string& s) {
  if (s.empty()) return std::wstring();
  int n = MultiByteToWideChar(CP_UTF8, 0, s.c_str(), (int)s.size(), NULL, 0);
  std::wstring w(n, 0);
  MultiByteToWideChar(CP_UTF8, 0, s.c_str(), (int)s.size(), &w[0], n);
  return w;
}
#endif

//' Open a camera through an ffmpeg child process (internal)
//'
//' @param args Full argument vector of ffmpeg; the first element is the executable.
//'   The command must write `rgb24` raw frames of `width` x `height` to stdout.
//' @param width,height Frame size written by ffmpeg.
//' @param log_file File that receives the standard error of ffmpeg.
//' @param timeout_ms Maximum time to wait for the first frame.
//' @noRd
// [[Rcpp::export]]
SEXP ffmpeg_camera_open_cpp(Rcpp::CharacterVector args, int width, int height,
                            std::string log_file, int timeout_ms = 15000) {
  if (args.size() < 1) Rcpp::stop("Empty ffmpeg command.");
  if (width <= 0 || height <= 0) Rcpp::stop("Invalid frame size %d x %d.", width, height);

  FfmpegCamera* cam = new FfmpegCamera();
  cam->width = width;
  cam->height = height;
  cam->frame_bytes = (size_t)width * (size_t)height * 3u;
  cam->latest.assign(cam->frame_bytes, 0);

#ifdef _WIN32
  SECURITY_ATTRIBUTES sa;
  sa.nLength = sizeof(sa);
  sa.lpSecurityDescriptor = NULL;
  sa.bInheritHandle = TRUE;
  HANDLE rd = NULL, wr = NULL;
  if (!CreatePipe(&rd, &wr, &sa, (DWORD)std::min<size_t>(cam->frame_bytes * 2, (size_t)1 << 28))) {
    delete cam;
    Rcpp::stop("Could not create the pipe for ffmpeg.");
  }
  SetHandleInformation(rd, HANDLE_FLAG_INHERIT, 0);
  HANDLE herr = CreateFileW(utf8_to_wide(log_file).c_str(), GENERIC_WRITE, FILE_SHARE_READ, &sa,
                            CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, NULL);
  HANDLE hin = CreateFileW(L"NUL", GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, &sa,
                           OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
  std::wstring cmd;
  for (R_xlen_t i = 0; i < args.size(); ++i) {
    if (i) cmd.push_back(L' ');
    cmd += quote_win_arg(utf8_to_wide(Rcpp::as<std::string>(args[i])));
  }
  STARTUPINFOW si;
  ZeroMemory(&si, sizeof(si));
  si.cb = sizeof(si);
  si.dwFlags = STARTF_USESTDHANDLES;
  si.hStdOutput = wr;
  si.hStdError = (herr != INVALID_HANDLE_VALUE) ? herr : NULL;
  si.hStdInput = (hin != INVALID_HANDLE_VALUE) ? hin : NULL;
  PROCESS_INFORMATION pi;
  ZeroMemory(&pi, sizeof(pi));
  std::vector<wchar_t> cmd_buf(cmd.begin(), cmd.end());
  cmd_buf.push_back(0);
  BOOL ok = CreateProcessW(NULL, cmd_buf.data(), NULL, NULL, TRUE, CREATE_NO_WINDOW, NULL, NULL,
                           &si, &pi);
  CloseHandle(wr);
  if (herr != INVALID_HANDLE_VALUE) CloseHandle(herr);
  if (hin != INVALID_HANDLE_VALUE) CloseHandle(hin);
  if (!ok) {
    CloseHandle(rd);
    delete cam;
    Rcpp::stop("Could not start ffmpeg (error %lu).", (unsigned long)GetLastError());
  }
  CloseHandle(pi.hThread);
  cam->proc = pi.hProcess;
  cam->pipe_rd = rd;
#else
  int fds[2];
  if (pipe(fds) != 0) {
    delete cam;
    Rcpp::stop("Could not create the pipe for ffmpeg.");
  }
  // the read end must not leak into ffmpeg or into processes started later by R
  fcntl(fds[0], F_SETFD, FD_CLOEXEC);
  std::vector<std::string> sargs(args.size());
  for (R_xlen_t i = 0; i < args.size(); ++i) sargs[i] = Rcpp::as<std::string>(args[i]);
  std::vector<char*> argv;
  for (auto& s : sargs) argv.push_back(&s[0]);
  argv.push_back(nullptr);

  posix_spawn_file_actions_t fa;
  posix_spawn_file_actions_init(&fa);
  posix_spawn_file_actions_addopen(&fa, 0, "/dev/null", O_RDONLY, 0);
  posix_spawn_file_actions_adddup2(&fa, fds[1], 1);
  posix_spawn_file_actions_addopen(&fa, 2, log_file.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
  posix_spawn_file_actions_addclose(&fa, fds[0]);
  posix_spawn_file_actions_addclose(&fa, fds[1]);
  pid_t pid = -1;
  int rc = posix_spawnp(&pid, argv[0], &fa, NULL, argv.data(), environ);
  posix_spawn_file_actions_destroy(&fa);
  ::close(fds[1]);
  if (rc != 0) {
    ::close(fds[0]);
    delete cam;
    Rcpp::stop("Could not start ffmpeg: %s.", std::strerror(rc));
  }
  cam->pid = pid;
  cam->pipe_fd = fds[0];
#endif

  cam->running = true;
  cam->worker = std::thread(ffmpeg_camera_worker, cam);

  // wait for the first frame (opening a device can take a few seconds)
  auto t0 = std::chrono::steady_clock::now();
  while (!cam->has_new_frame && !cam->stream_ended) {
    std::this_thread::sleep_for(std::chrono::milliseconds(10));
    auto el = std::chrono::duration_cast<std::chrono::milliseconds>(
      std::chrono::steady_clock::now() - t0).count();
    if (el > timeout_ms) break;
  }
  if (!cam->has_new_frame) {
    bool ended = cam->stream_ended;
    cam->close();
    delete cam;
    if (ended) Rcpp::stop("ffmpeg ended before delivering a frame.");
    Rcpp::stop("Timed out after %d ms waiting for the first camera frame.", timeout_ms);
  }

  SEXP ptr = PROTECT(R_MakeExternalPtr(cam, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(ptr, ffmpeg_camera_finalizer, (Rboolean)TRUE);
  UNPROTECT(1);
  return ptr;
}

//' Copy the latest ffmpeg camera frame into an RGB raw buffer (internal)
//'
//' Same contract as `grab_native_frame_cpp()`: `out_bm` holds `3 x w x h` bytes in RGB
//' order (pixel-interleaved, rows top to bottom), optionally cropped.
//' @noRd
// [[Rcpp::export]]
bool ffmpeg_camera_grab_cpp(SEXP cam_ptr, Rcpp::RawVector out_bm, int crop_x1 = 0,
                            int crop_y1 = 0, int crop_w = 0, int crop_h = 0,
                            int timeout_ms = 3000) {
  FfmpegCamera* cam = get_ffmpeg_camera(cam_ptr);
  if (!cam || cam->closed) return false;

  // wait for a frame newer than the last one returned
  auto t0 = std::chrono::steady_clock::now();
  while (!cam->has_new_frame && !cam->stream_ended) {
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
    auto el = std::chrono::duration_cast<std::chrono::milliseconds>(
      std::chrono::steady_clock::now() - t0).count();
    if (el > timeout_ms) return false;
  }
  if (!cam->has_new_frame) return false;

  const int w = cam->width;
  const int h = cam->height;
  int out_w = (crop_w > 0) ? crop_w : w;
  int out_h = (crop_h > 0) ? crop_h : h;
  int start_x = (crop_w > 0) ? std::max(0, std::min(w - 1, crop_x1)) : 0;
  int start_y = (crop_h > 0) ? std::max(0, std::min(h - 1, crop_y1)) : 0;
  out_w = std::min(out_w, w - start_x);
  out_h = std::min(out_h, h - start_y);
  if ((size_t)Rf_xlength(out_bm) < (size_t)out_w * (size_t)out_h * 3u) {
    Rcpp::stop("Output buffer is smaller than the frame.");
  }
  unsigned char* dst = RAW(out_bm);

  std::lock_guard<std::mutex> lock(cam->frame_mutex);
  const unsigned char* src = cam->latest.data();
  const size_t row_bytes = (size_t)out_w * 3u;
  for (int y = 0; y < out_h; ++y) {
    std::memcpy(dst + (size_t)y * row_bytes,
                src + ((size_t)(start_y + y) * w + start_x) * 3u, row_bytes);
  }
  cam->has_new_frame = false;
  return true;
}

//' Stop an ffmpeg camera (internal)
//' @noRd
// [[Rcpp::export]]
void ffmpeg_camera_close_cpp(SEXP cam_ptr) {
  if (TYPEOF(cam_ptr) != EXTPTRSXP) return;
  FfmpegCamera* cam = (FfmpegCamera*)R_ExternalPtrAddr(cam_ptr);
  if (cam) cam->close();
}

//' Number of frames read from the ffmpeg pipe so far (internal)
//' @noRd
// [[Rcpp::export]]
double ffmpeg_camera_frames_read_cpp(SEXP cam_ptr) {
  FfmpegCamera* cam = get_ffmpeg_camera(cam_ptr);
  return cam ? (double)cam->frames_read.load() : 0.0;
}

//' Convert an RGB frame buffer (3 x w x h raw) to a nativeRaster (internal)
//'
//' Used to show camera frames on the R graphics device where no native window exists.
//' @noRd
// [[Rcpp::export]]
Rcpp::IntegerMatrix rgb_buffer_to_native_raster_cpp(Rcpp::RawVector bm, int width, int height) {
  const size_t npix = (size_t)width * (size_t)height;
  if ((size_t)Rf_xlength(bm) < npix * 3u) Rcpp::stop("Buffer is smaller than the frame.");
  Rcpp::IntegerMatrix out(height, width);
  const unsigned char* p = RAW(bm);
  int* o = INTEGER(out);
  for (size_t i = 0; i < npix; ++i) {
    const unsigned char* px = p + i * 3u;
    o[i] = (int)(0xFF000000u | ((uint32_t)px[2] << 16) | ((uint32_t)px[1] << 8) | (uint32_t)px[0]);
  }
  out.attr("class") = "nativeRaster";
  out.attr("channels") = 4;
  return out;
}
