// Native display window for Linux and macOS through SDL2.
//
// Same contract as the Win32 window of native_camera.cpp (create -> show -> poll ->
// close), so video_detect_dl() drives both in the same way: frames are RGB buffers of
// dim c(3, w, h); poll returns 0 (continue), 1 (close requested) or 2 (paused); ESC or Q
// closes, Space pauses and F toggles fullscreen. The frame is uploaded to a streaming
// texture and scaled by the renderer (usually on the GPU), so showing a frame costs a few
// milliseconds instead of the tens of milliseconds of the R graphics device.
//
// SDL2 is optional: configure defines PLIMAN_HAVE_SDL2 only when SDL2 is found, and
// without it these functions report that no window is available and R falls back to the
// graphics device.

#include <Rcpp.h>
#include <string>
#include <algorithm>
#include <cmath>

#ifdef PLIMAN_HAVE_SDL2
#define SDL_MAIN_HANDLED
#include <SDL.h>
#ifdef __APPLE__
#include <pthread.h>
#endif

struct SdlWindow {
  SDL_Window* window = nullptr;
  SDL_Renderer* renderer = nullptr;
  SDL_Texture* texture = nullptr;
  int tex_w = 0;
  int tex_h = 0;
  bool should_close = false;
  bool is_paused = false;
  bool is_fullscreen = false;
  bool video_initialized = false;

  void close() {
    if (texture) { SDL_DestroyTexture(texture); texture = nullptr; }
    if (renderer) { SDL_DestroyRenderer(renderer); renderer = nullptr; }
    if (window) { SDL_DestroyWindow(window); window = nullptr; }
    if (video_initialized) {
      SDL_QuitSubSystem(SDL_INIT_VIDEO);
      video_initialized = false;
      // let the window manager process the destruction before R carries on
      SDL_PumpEvents();
    }
  }

  ~SdlWindow() { close(); }
};

static void sdl_window_finalizer(SEXP ptr) {
  SdlWindow* w = (SdlWindow*)R_ExternalPtrAddr(ptr);
  if (w) {
    delete w;
    R_ClearExternalPtr(ptr);
  }
}

static SdlWindow* get_sdl_window(SEXP ptr) {
  if (TYPEOF(ptr) != EXTPTRSXP) return nullptr;
  return (SdlWindow*)R_ExternalPtrAddr(ptr);
}

static void sdl_handle_events(SdlWindow* w) {
  SDL_Event ev;
  const Uint32 wid = w->window ? SDL_GetWindowID(w->window) : 0;
  while (SDL_PollEvent(&ev)) {
    switch (ev.type) {
      case SDL_QUIT:
        w->should_close = true;
        break;
      case SDL_WINDOWEVENT:
        if (ev.window.windowID == wid && ev.window.event == SDL_WINDOWEVENT_CLOSE) {
          w->should_close = true;
        }
        break;
      case SDL_KEYDOWN:
        if (ev.key.windowID != wid || ev.key.repeat) break;
        switch (ev.key.keysym.sym) {
          case SDLK_ESCAPE:
          case SDLK_q:
            w->should_close = true;
            break;
          case SDLK_SPACE:
            w->is_paused = !w->is_paused;
            break;
          case SDLK_f:
            w->is_fullscreen = !w->is_fullscreen;
            SDL_SetWindowFullscreen(w->window, w->is_fullscreen ? SDL_WINDOW_FULLSCREEN_DESKTOP : 0);
            break;
          default:
            break;
        }
        break;
      default:
        break;
    }
  }
}
#endif

//' Is the SDL2 display window compiled in? (internal)
//' @noRd
// [[Rcpp::export]]
bool has_sdl_window_cpp() {
#ifdef PLIMAN_HAVE_SDL2
  return true;
#else
  return false;
#endif
}

//' Create an SDL2 display window (internal)
//' @noRd
// [[Rcpp::export]]
SEXP sdl_window_create_cpp(std::string title = "pliman", int width = 640, int height = 480,
                           bool fullscreen = false) {
#ifdef PLIMAN_HAVE_SDL2
#ifdef __APPLE__
  // Cocoa windows can only be created on the main thread; elsewhere AppKit aborts the
  // whole process, so refuse and let R fall back to the graphics device.
  if (pthread_main_np() != 1) {
    Rcpp::stop("SDL2 windows need the main thread on macOS, and R is not running on it.");
  }
#endif
  SDL_SetMainReady();
  // keep Ctrl+C for R: SDL would otherwise turn SIGINT/SIGTERM into SDL_QUIT events
  SDL_SetHint(SDL_HINT_NO_SIGNAL_HANDLERS, "1");
  SDL_SetHint(SDL_HINT_RENDER_SCALE_QUALITY, "1");
  SDL_SetHint(SDL_HINT_VIDEO_ALLOW_SCREENSAVER, "1");
  if (SDL_InitSubSystem(SDL_INIT_VIDEO) != 0) {
    Rcpp::stop("Could not initialise SDL video: %s", SDL_GetError());
  }

  SdlWindow* w = new SdlWindow();
  w->video_initialized = true;

  // fit the window in 85% of the usable area of the display, as the Win32 window does
  int cw = std::max(1, width);
  int ch = std::max(1, height);
  SDL_Rect usable;
  if (!fullscreen && SDL_GetDisplayUsableBounds(0, &usable) == 0 && usable.w > 0 && usable.h > 0) {
    const int max_w = (int)(usable.w * 0.85);
    const int max_h = (int)(usable.h * 0.85);
    if (cw > max_w || ch > max_h) {
      const double s = std::min((double)max_w / cw, (double)max_h / ch);
      cw = std::max(320, (int)std::round(cw * s));
      ch = std::max(240, (int)std::round(ch * s));
    }
  }
  Uint32 flags = SDL_WINDOW_SHOWN | SDL_WINDOW_RESIZABLE | SDL_WINDOW_ALLOW_HIGHDPI;
  if (fullscreen) flags |= SDL_WINDOW_FULLSCREEN_DESKTOP;
  w->window = SDL_CreateWindow(title.c_str(), SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED,
                               cw, ch, flags);
  if (!w->window) {
    std::string err = SDL_GetError();
    delete w;
    Rcpp::stop("Could not create the SDL window: %s", err.c_str());
  }
  // no vsync: presenting must not hold the inference loop to the display rate
  w->renderer = SDL_CreateRenderer(w->window, -1, SDL_RENDERER_ACCELERATED);
  if (!w->renderer) w->renderer = SDL_CreateRenderer(w->window, -1, SDL_RENDERER_SOFTWARE);
  if (!w->renderer) {
    std::string err = SDL_GetError();
    delete w;
    Rcpp::stop("Could not create the SDL renderer: %s", err.c_str());
  }
  w->is_fullscreen = fullscreen;
  SDL_SetRenderDrawColor(w->renderer, 0, 0, 0, 255);
  SDL_RenderClear(w->renderer);
  SDL_RenderPresent(w->renderer);
  SDL_RaiseWindow(w->window);
  sdl_handle_events(w);

  SEXP ptr = PROTECT(R_MakeExternalPtr(w, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(ptr, sdl_window_finalizer, (Rboolean)TRUE);
  UNPROTECT(1);
  return ptr;
#else
  Rcpp::stop("pliman was built without SDL2, so no native window is available.");
  return R_NilValue;
#endif
}

//' Show an RGB frame (raw vector with dim c(3, w, h)) in an SDL2 window (internal)
//' @noRd
// [[Rcpp::export]]
void sdl_window_show_cpp(SEXP win_ptr, Rcpp::RawVector bm, bool preserve_aspect = true) {
#ifdef PLIMAN_HAVE_SDL2
  SdlWindow* w = get_sdl_window(win_ptr);
  if (!w || !w->renderer) return;
  SEXP dim_attr = Rf_getAttrib(bm, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return;
  const int* dims = INTEGER(dim_attr);
  const int fw = dims[1];
  const int fh = dims[2];
  if (fw <= 0 || fh <= 0 || (R_xlen_t)fw * fh * 3 > Rf_xlength(bm)) return;

  if (!w->texture || w->tex_w != fw || w->tex_h != fh) {
    if (w->texture) SDL_DestroyTexture(w->texture);
    w->texture = SDL_CreateTexture(w->renderer, SDL_PIXELFORMAT_RGB24,
                                   SDL_TEXTUREACCESS_STREAMING, fw, fh);
    if (!w->texture) return;
    w->tex_w = fw;
    w->tex_h = fh;
  }
  SDL_UpdateTexture(w->texture, NULL, RAW(bm), fw * 3);

  int ow = 0, oh = 0;
  SDL_GetRendererOutputSize(w->renderer, &ow, &oh);
  SDL_Rect dst = {0, 0, ow, oh};
  if (preserve_aspect && ow > 0 && oh > 0) {
    const double ai = (double)fw / fh;
    const double aw = (double)ow / oh;
    if (aw > ai) {
      dst.w = (int)std::round(oh * ai);
      dst.x = (ow - dst.w) / 2;
    } else {
      dst.h = (int)std::round(ow / ai);
      dst.y = (oh - dst.h) / 2;
    }
  }
  SDL_RenderClear(w->renderer);
  SDL_RenderCopy(w->renderer, w->texture, NULL, &dst);
  SDL_RenderPresent(w->renderer);
#endif
}

//' Process SDL2 window events: 0 continue, 1 close requested, 2 paused (internal)
//' @noRd
// [[Rcpp::export]]
int sdl_window_poll_cpp(SEXP win_ptr) {
#ifdef PLIMAN_HAVE_SDL2
  SdlWindow* w = get_sdl_window(win_ptr);
  if (!w || !w->window) return 1;
  sdl_handle_events(w);
  if (w->should_close) return 1;
  if (w->is_paused) return 2;
  return 0;
#else
  return 1;
#endif
}

//' Set the title of an SDL2 window (internal)
//' @noRd
// [[Rcpp::export]]
void sdl_window_set_title_cpp(SEXP win_ptr, std::string title) {
#ifdef PLIMAN_HAVE_SDL2
  SdlWindow* w = get_sdl_window(win_ptr);
  if (w && w->window) SDL_SetWindowTitle(w->window, title.c_str());
#endif
}

//' Close an SDL2 window (internal)
//' @noRd
// [[Rcpp::export]]
void sdl_window_close_cpp(SEXP win_ptr) {
#ifdef PLIMAN_HAVE_SDL2
  SdlWindow* w = get_sdl_window(win_ptr);
  if (w) w->close();
#endif
}
