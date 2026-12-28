// onnx_inference.cpp — Direct C++ Dynamic Loader and Inference Engine for ONNX Runtime in pliman
// Zero external R packages, zero Python, zero compile-time library linkage.

#include <RcppArmadillo.h>
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>
#include <functional>
#include <cmath>
#include <map>
#include <memory>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <limits>
#include <cstdio>
#include <thread>
#include <mutex>
#include <sys/stat.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

// Ensure SAL macros are cleanly defined and do not emit unused-result warnings under GCC
#ifdef _Check_return_
#undef _Check_return_
#endif
#define _Check_return_

#ifndef _Frees_ptr_opt_
#define _Frees_ptr_opt_
#endif

#include "onnxruntime_c_api.h"
#include "dense_zncc.h"

// [[Rcpp::depends(RcppArmadillo)]]

typedef const OrtApiBase* (ORT_API_CALL *OrtGetApiBaseFn)(void);

static void* g_ort_lib_handle = NULL;
static const OrtApi* g_ort_api = NULL;
static std::string g_current_lib_path = "";
// OrtApi version actually obtained from the loaded library. Entries added to the OrtApi
// struct after this version must not be dereferenced (older runtimes return a shorter
// table), so provider helpers check it before calling e.g. the *_V2 appenders.
static uint32_t g_ort_api_version = 0;

#ifdef _WIN32
#include <dxgi.h>
#include <dxgi1_4.h>
typedef HRESULT (WINAPI *CreateDXGIFactory1Fn)(REFIID, void**);
typedef OrtStatus* (*OrtAppendDMLFn)(OrtSessionOptions*, int);

static bool g_gpu_probed = false;
static int g_cached_best_gpu_id = 0;
static std::string g_cached_best_gpu_name = "Default GPU";
static double g_cached_best_gpu_vram = 0.0;

static int find_best_gpu_id(std::string* out_name = NULL, double* out_vram = NULL) {
  if (g_gpu_probed) {
    if (out_name) *out_name = g_cached_best_gpu_name;
    if (out_vram) *out_vram = g_cached_best_gpu_vram;
    return g_cached_best_gpu_id;
  }

  HMODULE hDxgi = LoadLibraryA("dxgi.dll");
  if (!hDxgi) return 0;

  CreateDXGIFactory1Fn create_dxgi1 = (CreateDXGIFactory1Fn)GetProcAddress(hDxgi, "CreateDXGIFactory1");
  if (!create_dxgi1) {
    FreeLibrary(hDxgi);
    return 0;
  }

  static const GUID IID_IDXGIFactory1_Val = {
    0x770aae78, 0xf26f, 0x4dba, { 0xa8, 0x29, 0x25, 0x3c, 0x83, 0xd1, 0xb3, 0x87 }
  };

  IDXGIFactory1* pFactory = NULL;
  HRESULT hr = create_dxgi1(IID_IDXGIFactory1_Val, (void**)&pFactory);
  if (FAILED(hr) || !pFactory) {
    FreeLibrary(hDxgi);
    return 0;
  }

  int best_id = 0;
  SIZE_T max_vram = 0;
  std::string best_name = "Default GPU";

  IDXGIAdapter1* pAdapter = NULL;
  UINT i = 0;
  while (pFactory->EnumAdapters1(i, &pAdapter) != DXGI_ERROR_NOT_FOUND) {
    DXGI_ADAPTER_DESC1 desc;
    pAdapter->GetDesc1(&desc);

    if (!(desc.Flags & DXGI_ADAPTER_FLAG_SOFTWARE)) {
      if (desc.DedicatedVideoMemory > max_vram) {
        max_vram = desc.DedicatedVideoMemory;
        best_id = (int)i;

        int sz = WideCharToMultiByte(CP_UTF8, 0, desc.Description, -1, NULL, 0, NULL, NULL);
        std::string n(sz - 1, 0);
        WideCharToMultiByte(CP_UTF8, 0, desc.Description, -1, &n[0], sz, NULL, NULL);
        best_name = n;
      }
    }
    pAdapter->Release();
    ++i;
  }
  pFactory->Release();
  FreeLibrary(hDxgi);

  g_cached_best_gpu_id = best_id;
  g_cached_best_gpu_name = best_name;
  g_cached_best_gpu_vram = (double)max_vram / (1024.0 * 1024.0);
  g_gpu_probed = true;

  if (out_name) *out_name = best_name;
  if (out_vram) *out_vram = g_cached_best_gpu_vram;
  return best_id;
}

// Dedicated video memory used by *this process* on DXGI adapter `adapter_id`, and the
// budget the OS currently grants it (DXGI 1.4). When usage exceeds the budget, WDDM
// demotes allocations to system memory; a DirectML session created in that state keeps
// part of its working set there and stays slow even after memory is freed.
static bool dxgi_vram_usage(int adapter_id, double* usage_mb, double* budget_mb) {
  HMODULE hDxgi = LoadLibraryA("dxgi.dll");
  if (!hDxgi) return false;
  CreateDXGIFactory1Fn create_dxgi1 = (CreateDXGIFactory1Fn)GetProcAddress(hDxgi, "CreateDXGIFactory1");
  if (!create_dxgi1) { FreeLibrary(hDxgi); return false; }
  static const GUID IID_Factory1 = { 0x770aae78, 0xf26f, 0x4dba, { 0xa8, 0x29, 0x25, 0x3c, 0x83, 0xd1, 0xb3, 0x87 } };
  static const GUID IID_Adapter3 = { 0x645967a4, 0x1392, 0x4310, { 0xa7, 0x98, 0x80, 0x53, 0xce, 0x3e, 0x93, 0xfd } };
  IDXGIFactory1* factory = NULL;
  bool ok = false;
  if (SUCCEEDED(create_dxgi1(IID_Factory1, (void**)&factory)) && factory) {
    IDXGIAdapter1* a1 = NULL;
    if (factory->EnumAdapters1((UINT)std::max(0, adapter_id), &a1) == S_OK && a1) {
      IDXGIAdapter3* a3 = NULL;
      if (SUCCEEDED(a1->QueryInterface(IID_Adapter3, (void**)&a3)) && a3) {
        DXGI_QUERY_VIDEO_MEMORY_INFO info;
        if (SUCCEEDED(a3->QueryVideoMemoryInfo(0, DXGI_MEMORY_SEGMENT_GROUP_LOCAL, &info))) {
          if (usage_mb) *usage_mb = (double)info.CurrentUsage / (1024.0 * 1024.0);
          if (budget_mb) *budget_mb = (double)info.Budget / (1024.0 * 1024.0);
          ok = true;
        }
        a3->Release();
      }
      a1->Release();
    }
    factory->Release();
  }
  FreeLibrary(hDxgi);
  return ok;
}
#endif

// Process video-memory usage and budget in MB for a DXGI adapter (-1 = default GPU).
// [[Rcpp::export]]
Rcpp::NumericVector pliman_vram_usage_cpp(int device_id = -1) {
  double u = NA_REAL, b = NA_REAL;
#ifdef _WIN32
  int id = (device_id >= 0) ? device_id : find_best_gpu_id();
  if (!dxgi_vram_usage(id, &u, &b)) { u = NA_REAL; b = NA_REAL; }
#else
  (void)device_id;
#endif
  return Rcpp::NumericVector::create(Rcpp::Named("usage_mb") = u, Rcpp::Named("budget_mb") = b);
}

// [[Rcpp::export]]
Rcpp::List pliman_gpu_info_cpp() {
#ifdef _WIN32
  HMODULE hDxgi = LoadLibraryA("dxgi.dll");
  if (!hDxgi) return Rcpp::List::create(Rcpp::Named("available") = false);

  CreateDXGIFactory1Fn create_dxgi1 = (CreateDXGIFactory1Fn)GetProcAddress(hDxgi, "CreateDXGIFactory1");
  if (!create_dxgi1) {
    FreeLibrary(hDxgi);
    return Rcpp::List::create(Rcpp::Named("available") = false);
  }

  static const GUID IID_IDXGIFactory1_Val = {
    0x770aae78, 0xf26f, 0x4dba, { 0xa8, 0x29, 0x25, 0x3c, 0x83, 0xd1, 0xb3, 0x87 }
  };

  IDXGIFactory1* pFactory = NULL;
  HRESULT hr = create_dxgi1(IID_IDXGIFactory1_Val, (void**)&pFactory);
  if (FAILED(hr) || !pFactory) {
    FreeLibrary(hDxgi);
    return Rcpp::List::create(Rcpp::Named("available") = false);
  }

  std::vector<int> ids;
  std::vector<std::string> names;
  std::vector<double> vram_mb;
  std::vector<bool> is_dedicated;
  int best_id = 0;
  SIZE_T max_vram = 0;

  IDXGIAdapter1* pAdapter = NULL;
  UINT i = 0;
  while (pFactory->EnumAdapters1(i, &pAdapter) != DXGI_ERROR_NOT_FOUND) {
    DXGI_ADAPTER_DESC1 desc;
    pAdapter->GetDesc1(&desc);

    if (!(desc.Flags & DXGI_ADAPTER_FLAG_SOFTWARE)) {
      int sz = WideCharToMultiByte(CP_UTF8, 0, desc.Description, -1, NULL, 0, NULL, NULL);
      std::string n(sz - 1, 0);
      WideCharToMultiByte(CP_UTF8, 0, desc.Description, -1, &n[0], sz, NULL, NULL);

      double vram = (double)desc.DedicatedVideoMemory / (1024.0 * 1024.0);
      ids.push_back((int)i);
      names.push_back(n);
      vram_mb.push_back(vram);
      is_dedicated.push_back(desc.DedicatedVideoMemory > 512 * 1024 * 1024);

      if (desc.DedicatedVideoMemory > max_vram) {
        max_vram = desc.DedicatedVideoMemory;
        best_id = (int)i;
      }
    }
    pAdapter->Release();
    ++i;
  }
  pFactory->Release();
  FreeLibrary(hDxgi);

  return Rcpp::List::create(
    Rcpp::Named("available") = true,
    Rcpp::Named("device_id") = ids,
    Rcpp::Named("name") = names,
    Rcpp::Named("vram_mb") = vram_mb,
    Rcpp::Named("is_dedicated") = is_dedicated,
    Rcpp::Named("default_device_id") = best_id
  );
#else
  return Rcpp::List::create(Rcpp::Named("available") = false);
#endif
}

static void clear_onnx_sessions_internal();
static void get_session_io_names(const OrtApi* ort, OrtSession* session,
                                 std::vector<std::string>& in_names_str,
                                 std::vector<const char*>& in_names,
                                 std::vector<std::string>& out_names_str,
                                 std::vector<const char*>& out_names);

static const OrtApi* get_ort_api(const std::string& lib_path) {
  if (g_ort_api != NULL && g_current_lib_path == lib_path) {
    return g_ort_api;
  }
  if (g_ort_api != NULL && g_current_lib_path != lib_path) {
    clear_onnx_sessions_internal();
    g_ort_api = NULL;
    g_ort_lib_handle = NULL;
  }
  g_current_lib_path = lib_path;

#ifdef _WIN32
  int size_needed = MultiByteToWideChar(CP_UTF8, 0, lib_path.c_str(), (int)lib_path.size(), NULL, 0);
  std::wstring wpath(size_needed, 0);
  MultiByteToWideChar(CP_UTF8, 0, lib_path.c_str(), (int)lib_path.size(), &wpath[0], size_needed);
  HMODULE hMod = LoadLibraryW(wpath.c_str());
  if (!hMod) {
    hMod = LoadLibraryA(lib_path.c_str());
  }
  if (!hMod) {
    Rcpp::stop("Failed to load ONNX Runtime C++ library from: " + lib_path + ". Please run `onnx_install()` to download it.");
  }
  OrtGetApiBaseFn get_base = (OrtGetApiBaseFn)GetProcAddress(hMod, "OrtGetApiBase");
  if (!get_base) {
    Rcpp::stop("Failed to locate entry point OrtGetApiBase in: " + lib_path);
  }
  g_ort_lib_handle = (void*)hMod;
#else
  void* hMod = dlopen(lib_path.c_str(), RTLD_NOW | RTLD_GLOBAL);
  if (!hMod) {
    Rcpp::stop("Failed to load ONNX Runtime library from: " + lib_path + ". Please run `onnx_install()` to download it.");
  }
  OrtGetApiBaseFn get_base = (OrtGetApiBaseFn)dlsym(hMod, "OrtGetApiBase");
  if (!get_base) {
    Rcpp::stop("Failed to locate OrtGetApiBase in: " + lib_path);
  }
  g_ort_lib_handle = hMod;
#endif

  const OrtApiBase* api_base = get_base();
  if (!api_base) {
    Rcpp::stop("OrtGetApiBase returned NULL.");
  }

  g_ort_api = api_base->GetApi(ORT_API_VERSION);
  g_ort_api_version = g_ort_api ? (uint32_t)ORT_API_VERSION : 0;
  if (!g_ort_api) {
    for (uint32_t v = ORT_API_VERSION; v >= 1; --v) {
      g_ort_api = api_base->GetApi(v);
      if (g_ort_api) { g_ort_api_version = v; break; }
    }
  }
  if (!g_ort_api) {
    Rcpp::stop("Failed to obtain OrtApi structure from ONNX Runtime.");
  }
  return g_ort_api;
}

// Helper: IEEE 754 half-precision float (16-bit) to double conversion
static inline double half_to_double(uint16_t h) {
  uint32_t sign = (h >> 15) & 0x0001;
  uint32_t exp  = (h >> 10) & 0x001f;
  uint32_t mant = h & 0x03ff;

  if (exp == 0) {
    if (mant == 0) {
      return sign ? -0.0 : 0.0;
    } else {
      // Subnormal
      while ((mant & 0x0400) == 0) {
        mant <<= 1;
        exp--;
      }
      exp++;
      mant &= ~0x0400;
      uint32_t f = (sign << 31) | ((exp + (127 - 15)) << 23) | (mant << 13);
      float res = 0.0f;
      std::memcpy(&res, &f, 4);
      return (double)res;
    }
  } else if (exp == 31) {
    uint32_t f = (sign << 31) | (0xff << 23) | (mant << 13);
    float res = 0.0f;
    std::memcpy(&res, &f, 4);
    return (double)res;
  }

  uint32_t f = (sign << 31) | ((exp + (127 - 15)) << 23) | (mant << 13);
  float res = 0.0f;
  std::memcpy(&res, &f, 4);
  return (double)res;
}

// Per-session metadata cached once at session creation (names, input types/dims, flags).
// Owned by g_session_meta; CachedSession copies hold a raw pointer that stays valid
// until the session is evicted.
struct SessionMeta {
  std::string key;
  std::string model_path;
  int num_threads = 0;
  int device_id = -1;
  bool requested_gpu = false;
  bool is_gpu = false;
  bool fell_back_to_cpu = false;
  bool warmed_up = false;
  // Execution provider that actually serves the session: "cpu", "dml", "cuda",
  // "tensorrt", "coreml" or "openvino".
  std::string provider = "cpu";
  // Optimized-graph disk cache (PLIMAN_ORT_OPT_CACHE): "off", "hit" (loaded from a
  // previously saved optimized graph) or "saved" (optimized graph written this time).
  std::string graph_cache = "off";
  double create_ms = 0.0;
  // Why a requested GPU session runs on the CPU ("" otherwise). When the GPU session
  // itself failed to build (typically out of VRAM because another process holds it),
  // the failure may be transient: `retry_gpu_at` schedules a new GPU attempt instead of
  // keeping the CPU fallback for the rest of the R session.
  std::string fallback_reason;
  bool retry_gpu = false;
  std::chrono::steady_clock::time_point retry_gpu_at{};
  // VRAM bookkeeping (Windows / DXGI): when the session was last used, and whether it
  // was built while the process exceeded its video-memory budget (see
  // relieve_vram_pressure()); such a session is rebuilt once memory is available.
  std::chrono::steady_clock::time_point last_used_time{};
  bool vram_pressured = false;
  std::chrono::steady_clock::time_point vram_check_at{};
  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  std::vector<ONNXTensorElementDataType> in_types;
  std::vector<std::vector<int64_t> > in_dims;
  ONNXTensorElementDataType in_elem_type = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  bool batch_dynamic = false;
  bool spatial_dynamic = true;
  uint64_t last_used = 0;
};

struct CachedSession {
  OrtSession* session = NULL;
  OrtSessionOptions* options = NULL;
  OrtEnv* env = NULL;             // alias of the process-wide g_ort_env (not owned)
  OrtMemoryInfo* mem_info = NULL;
  int64_t file_mtime = 0;
  int64_t file_size = 0;
  SessionMeta* meta = NULL;
  std::chrono::steady_clock::time_point last_stat_time{};
};

static void get_file_stat(const std::string& path, int64_t& out_mtime, int64_t& out_size) {
  out_mtime = 0;
  out_size = 0;
#ifdef _WIN32
  struct _stat64 st;
  int size_needed = MultiByteToWideChar(CP_UTF8, 0, path.c_str(), (int)path.size(), NULL, 0);
  std::wstring wpath(size_needed, 0);
  MultiByteToWideChar(CP_UTF8, 0, path.c_str(), (int)path.size(), &wpath[0], size_needed);
  if (_wstat64(wpath.c_str(), &st) == 0) {
    out_mtime = (int64_t)st.st_mtime;
    out_size = (int64_t)st.st_size;
  }
#else
  struct stat st;
  if (stat(path.c_str(), &st) == 0) {
    out_mtime = (int64_t)st.st_mtime;
    out_size = (int64_t)st.st_size;
  }
#endif
}

static std::map<std::string, CachedSession> g_session_cache;
static std::map<std::string, std::unique_ptr<SessionMeta> > g_session_meta;
static std::map<OrtSession*, SessionMeta*> g_session_meta_by_ptr;
static std::vector<std::string> g_session_lru_order;
static OrtEnv* g_ort_env = NULL;
static size_t g_max_sessions = 0;   // 0 = unresolved (env var PLIMAN_ONNX_MAX_SESSIONS, default 8)
static uint64_t g_session_tick = 0;

static size_t resolve_max_sessions() {
  if (g_max_sessions == 0) {
    size_t v = 8;
    const char* ev = std::getenv("PLIMAN_ONNX_MAX_SESSIONS");
    if (ev != NULL) {
      long n = std::strtol(ev, NULL, 10);
      if (n >= 1 && n <= 256) v = (size_t)n;
    }
    g_max_sessions = v;
  }
  return g_max_sessions;
}

static bool ort_spinning_enabled() {
  static int cached = -1;
  if (cached < 0) {
    // ONNX Runtime's default (spinning on) unless PLIMAN_ORT_SPIN=0/false: measurements
    // showed no latency gain from disabling it, but it frees CPU for other processes.
    const char* ev = std::getenv("PLIMAN_ORT_SPIN");
    cached = (ev != NULL && (ev[0] == '0' || ev[0] == 'f' || ev[0] == 'F')) ? 0 : 1;
  }
  return cached == 1;
}

static inline void ort_ignore_status(const OrtApi* ort, OrtStatus* st);

// ------------------------------------------------------------------------------------
// Execution-provider and session-creation configuration
//
// Read from environment variables at session-creation time (cheap: sessions are created
// rarely), so the R setters (pliman_gpu_provider(), pliman_onnx_profiling(),
// pliman_onnx_graph_cache()) only need Sys.setenv() and the settings are inherited by
// mirai / callr workers started afterwards.
//
//   PLIMAN_GPU_PROVIDER    auto | dml | cuda | tensorrt | coreml | openvino
//                          (used only when a GPU session is requested; default "auto",
//                          which means CUDA when the loaded runtime has it, else DirectML)
//   PLIMAN_TRT_CACHE_DIR   TensorRT engine/timing cache directory
//   PLIMAN_TRT_FP16        1 = let TensorRT build FP16 kernels
//   PLIMAN_ORT_PROFILE     prefix (directory + stem) for ONNX Runtime JSON profiles
//   PLIMAN_ORT_OPT_CACHE   directory for optimized CPU graphs (session start-up cache)
// ------------------------------------------------------------------------------------
static std::string env_string(const char* name) {
  const char* v = std::getenv(name);
  return (v != NULL) ? std::string(v) : std::string();
}

static std::string lower_copy(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), ::tolower);
  return s;
}

static std::string resolve_gpu_provider_pref() {
  std::string p = lower_copy(env_string("PLIMAN_GPU_PROVIDER"));
  if (p == "directml") p = "dml";
  if (p == "trt") p = "tensorrt";
  if (p != "dml" && p != "cuda" && p != "tensorrt" && p != "coreml" && p != "openvino") p = "auto";
  return p;
}

#ifdef _WIN32
static std::wstring utf8_to_wide(const std::string& s) {
  if (s.empty()) return std::wstring();
  int n = MultiByteToWideChar(CP_UTF8, 0, s.c_str(), (int)s.size(), NULL, 0);
  std::wstring w(n, 0);
  MultiByteToWideChar(CP_UTF8, 0, s.c_str(), (int)s.size(), &w[0], n);
  return w;
}
#endif

static bool file_exists_utf8(const std::string& path) {
#ifdef _WIN32
  struct _stat64 st;
  return _wstat64(utf8_to_wide(path).c_str(), &st) == 0;
#else
  struct stat st;
  return stat(path.c_str(), &st) == 0;
#endif
}

static bool rename_utf8(const std::string& from, const std::string& to) {
#ifdef _WIN32
  return MoveFileExW(utf8_to_wide(from).c_str(), utf8_to_wide(to).c_str(),
                     MOVEFILE_REPLACE_EXISTING) != 0;
#else
  return std::rename(from.c_str(), to.c_str()) == 0;
#endif
}

static void remove_utf8(const std::string& path) {
#ifdef _WIN32
  DeleteFileW(utf8_to_wide(path).c_str());
#else
  std::remove(path.c_str());
#endif
}

static std::string path_basename(const std::string& p) {
  size_t k = p.find_last_of("/\\");
  return (k == std::string::npos) ? p : p.substr(k + 1);
}

// Execution providers compiled into the loaded runtime (e.g. "CUDAExecutionProvider").
static std::vector<std::string> ort_available_providers(const OrtApi* ort) {
  std::vector<std::string> out;
  char** names = NULL;
  int n = 0;
  OrtStatus* st = ort->GetAvailableProviders(&names, &n);
  if (st != NULL) { ort->ReleaseStatus(st); return out; }
  for (int i = 0; i < n; ++i) if (names[i]) out.push_back(std::string(names[i]));
  if (names) {
    OrtStatus* st2 = ort->ReleaseAvailableProviders(names, n);
    if (st2) ort->ReleaseStatus(st2);
  }
  return out;
}

static bool ort_has_provider(const OrtApi* ort, const char* ep_name) {
  std::vector<std::string> av = ort_available_providers(ort);
  return std::find(av.begin(), av.end(), std::string(ep_name)) != av.end();
}

static bool ort_append_status_ok(const OrtApi* ort, OrtStatus* st, std::string* err) {
  if (st == NULL) return true;
  if (err) *err = ort->GetErrorMessage(st);
  ort->ReleaseStatus(st);
  return false;
}

// PLIMAN_CUDA_NHWC=1 asks the CUDA provider for channels-last (NHWC) convolution kernels
// (`prefer_nhwc`). They help on GPUs with Tensor Cores (RTX 20xx and newer), mostly with
// FP16 models; builds compiled without NHWC support reject the key and the provider is
// then attached without it.
static bool env_flag_on(const char* name) {
  const char* ev = std::getenv(name);
  return ev != NULL && (ev[0] == '1' || ev[0] == 't' || ev[0] == 'T' || ev[0] == 'y' || ev[0] == 'Y');
}

static bool append_cuda_provider(const OrtApi* ort, OrtSessionOptions* opts, int cuda_dev,
                                 std::string* err, bool cuda_graph = false) {
  if (g_ort_api_version < 13 || !ort_has_provider(ort, "CUDAExecutionProvider")) return false;
  OrtCUDAProviderOptionsV2* co = NULL;
  if (!ort_append_status_ok(ort, ort->CreateCUDAProviderOptions(&co), err) || co == NULL) return false;
  const std::string dev = std::to_string(cuda_dev < 0 ? 0 : cuda_dev);
  // kSameAsRequested keeps the BFC arena from doubling past what the model needs, which
  // matters on 4-6 GB cards running SAM + DINO side by side.
  std::vector<const char*> keys, vals;
  keys.push_back("device_id"); vals.push_back(dev.c_str());
  keys.push_back("arena_extend_strategy"); vals.push_back("kSameAsRequested");
  keys.push_back("cudnn_conv_use_max_workspace"); vals.push_back("1");
  if (cuda_graph) { keys.push_back("enable_cuda_graph"); vals.push_back("1"); }
  const bool nhwc = env_flag_on("PLIMAN_CUDA_NHWC");
  if (nhwc) { keys.push_back("prefer_nhwc"); vals.push_back("1"); }
  bool ok = ort_append_status_ok(ort, ort->UpdateCUDAProviderOptions(co, keys.data(), vals.data(), keys.size()), err);
  if (!ok && nhwc) {
    keys.pop_back(); vals.pop_back();
    ok = ort_append_status_ok(ort, ort->UpdateCUDAProviderOptions(co, keys.data(), vals.data(), keys.size()), err);
  }
  if (ok) ok = ort_append_status_ok(ort, ort->SessionOptionsAppendExecutionProvider_CUDA_V2(opts, co), err);
  ort->ReleaseCUDAProviderOptions(co);
  return ok;
}

static bool append_tensorrt_provider(const OrtApi* ort, OrtSessionOptions* opts, int cuda_dev,
                                     std::string* err) {
  if (g_ort_api_version < 10 || !ort_has_provider(ort, "TensorrtExecutionProvider")) return false;
  OrtTensorRTProviderOptionsV2* to = NULL;
  if (!ort_append_status_ok(ort, ort->CreateTensorRTProviderOptions(&to), err) || to == NULL) return false;
  const std::string dev = std::to_string(cuda_dev < 0 ? 0 : cuda_dev);
  const std::string cache_dir = env_string("PLIMAN_TRT_CACHE_DIR");
  const std::string fp16 = env_string("PLIMAN_TRT_FP16");
  const bool use_fp16 = !fp16.empty() && (fp16[0] == '1' || fp16[0] == 't' || fp16[0] == 'T');
  std::vector<const char*> keys, vals;
  keys.push_back("device_id"); vals.push_back(dev.c_str());
  keys.push_back("trt_fp16_enable"); vals.push_back(use_fp16 ? "1" : "0");
  if (!cache_dir.empty()) {
    // Engine builds take seconds to minutes; caching them per model/GPU makes every
    // later session start almost instantly.
    keys.push_back("trt_engine_cache_enable"); vals.push_back("1");
    keys.push_back("trt_engine_cache_path"); vals.push_back(cache_dir.c_str());
    keys.push_back("trt_timing_cache_enable"); vals.push_back("1");
    keys.push_back("trt_timing_cache_path"); vals.push_back(cache_dir.c_str());
  }
  bool ok = ort_append_status_ok(ort, ort->UpdateTensorRTProviderOptions(to, keys.data(), vals.data(), keys.size()), err);
  if (ok) ok = ort_append_status_ok(ort, ort->SessionOptionsAppendExecutionProvider_TensorRT_V2(opts, to), err);
  ort->ReleaseTensorRTProviderOptions(to);
  // Nodes TensorRT cannot take go to CUDA rather than to the CPU.
  if (ok) { std::string e2; (void)append_cuda_provider(ort, opts, cuda_dev, &e2); }
  return ok;
}

static bool append_dml_provider(const OrtApi* ort, OrtSessionOptions* opts, int dml_dev,
                                std::string* err) {
#ifdef _WIN32
  if (g_ort_lib_handle == NULL) return false;
  OrtAppendDMLFn append_dml = (OrtAppendDMLFn)GetProcAddress((HMODULE)g_ort_lib_handle,
                                                             "OrtSessionOptionsAppendExecutionProvider_DML");
  if (!append_dml) return false;
  if (!ort_append_status_ok(ort, append_dml(opts, dml_dev), err)) return false;
  // DirectML requires sequential execution without memory patterns.
  ort_ignore_status(ort, ort->DisableMemPattern(opts));
  ort_ignore_status(ort, ort->SetSessionExecutionMode(opts, ORT_SEQUENTIAL));
  return true;
#else
  (void)ort; (void)opts; (void)dml_dev; (void)err;
  return false;
#endif
}

static bool append_coreml_provider(const OrtApi* ort, OrtSessionOptions* opts, std::string* err) {
  if (!ort_has_provider(ort, "CoreMLExecutionProvider")) return false;
  if (g_ort_api_version >= 12) {
    const char* keys[] = { "ModelFormat" };
    const char* vals[] = { "MLProgram" };
    if (ort_append_status_ok(ort, ort->SessionOptionsAppendExecutionProvider(opts, "CoreML", keys, vals, 1), err)) {
      return true;
    }
  }
#ifndef _WIN32
  typedef OrtStatus* (*OrtAppendCoreMLFn)(OrtSessionOptions*, uint32_t);
  OrtAppendCoreMLFn fn = g_ort_lib_handle
    ? (OrtAppendCoreMLFn)dlsym(g_ort_lib_handle, "OrtSessionOptionsAppendExecutionProvider_CoreML")
    : NULL;
  if (fn) return ort_append_status_ok(ort, fn(opts, 0), err);
#endif
  return false;
}

static bool append_openvino_provider(const OrtApi* ort, OrtSessionOptions* opts, std::string* err) {
  if (g_ort_api_version < 18 || !ort_has_provider(ort, "OpenVINOExecutionProvider")) return false;
  std::string dev = env_string("PLIMAN_OPENVINO_DEVICE");
  if (dev.empty()) dev = "AUTO:GPU,CPU";
  const char* keys[] = { "device_type" };
  const char* vals[] = { dev.c_str() };
  return ort_append_status_ok(ort, ort->SessionOptionsAppendExecutionProvider_OpenVINO_V2(opts, keys, vals, 1), err);
}

// Appends the preferred accelerator to `opts`. An explicit preference that cannot be
// honoured by the loaded runtime falls through to the automatic chain (CUDA, then
// DirectML), so a session is never left without an accelerator just because the
// preference names a provider this build lacks. Returns the provider that was attached,
// or "" when none could be (the caller then builds a CPU session).
static std::string append_gpu_provider(const OrtApi* ort, OrtSessionOptions* opts,
                                       const std::string& pref, int dml_dev, int cuda_dev,
                                       std::string* err) {
  std::vector<std::string> chain;
  if (pref != "auto") chain.push_back(pref);
  chain.push_back("cuda");
  chain.push_back("dml");
  for (size_t i = 0; i < chain.size(); ++i) {
    const std::string& p = chain[i];
    bool ok = false;
    if (p == "cuda") ok = append_cuda_provider(ort, opts, cuda_dev, err);
    else if (p == "tensorrt") ok = append_tensorrt_provider(ort, opts, cuda_dev, err);
    else if (p == "dml") ok = append_dml_provider(ort, opts, dml_dev, err);
    else if (p == "coreml") ok = append_coreml_provider(ort, opts, err);
    else if (p == "openvino") ok = append_openvino_provider(ort, opts, err);
    if (ok) return p;
  }
  return std::string();
}

// FNV-1a style 64-bit hash over an entire byte range, consuming 8 bytes per step.
// Used to key the SAM 2.1 encoder feature cache on the full input tensor: an earlier
// version hashed only ~4096 sampled elements, so two different frames of the same
// fixed-camera scene could collide and silently reuse stale embeddings.
static uint64_t hash_bytes64(const void* p, size_t nbytes) {
  const uint8_t* b = (const uint8_t*)p;
  uint64_t h = 1469598103934665603ULL;
  size_t i = 0;
  for (; i + 8 <= nbytes; i += 8) {
    uint64_t v;
    std::memcpy(&v, b + i, 8);
    h ^= v;
    h *= 1099511628211ULL;
    h ^= (h >> 29);
  }
  for (; i < nbytes; ++i) {
    h ^= (uint64_t)b[i];
    h *= 1099511628211ULL;
  }
  return h;
}

struct CachedEncoderFeatures {
  bool valid = false;
  uint64_t tensor_hash = 0;
  size_t tensor_size = 0;
  std::string enc_path;
  std::vector<float> hr0;
  std::vector<float> hr1;
  std::vector<float> embed;
  uint64_t last_used = 0;
};

// Several encoder outputs are retained (LRU), not just the most recent one: labelling
// one image for multiple classes, the interactive review loop, and stepping back to a
// previous image all re-encode the same pixels otherwise. Capacity is set by
// PLIMAN_SAM_CACHE (default 4); each entry holds ~16 MB of float features.
static std::vector<CachedEncoderFeatures> g_encoder_cache;
static uint64_t g_encoder_tick = 0;

static size_t resolve_encoder_cache_size() {
  static size_t cached = 0;
  if (cached == 0) {
    cached = 4;
    const char* ev = std::getenv("PLIMAN_SAM_CACHE");
    if (ev != NULL) {
      long v = std::strtol(ev, NULL, 10);
      if (v >= 1 && v <= 64) cached = (size_t)v;
    }
  }
  return cached;
}

static CachedEncoderFeatures* encoder_cache_find(const std::string& enc_path,
                                                 uint64_t hash, size_t tensor_size) {
  for (size_t i = 0; i < g_encoder_cache.size(); ++i) {
    CachedEncoderFeatures& e = g_encoder_cache[i];
    if (e.valid && e.tensor_hash == hash && e.tensor_size == tensor_size &&
        e.enc_path == enc_path) {
      e.last_used = ++g_encoder_tick;
      return &e;
    }
  }
  return NULL;
}

static CachedEncoderFeatures* encoder_cache_slot() {
  for (size_t i = 0; i < g_encoder_cache.size(); ++i) {
    if (!g_encoder_cache[i].valid) return &g_encoder_cache[i];
  }
  if (g_encoder_cache.size() < resolve_encoder_cache_size()) {
    g_encoder_cache.push_back(CachedEncoderFeatures());
    return &g_encoder_cache.back();
  }
  CachedEncoderFeatures* lru = &g_encoder_cache[0];
  for (size_t i = 1; i < g_encoder_cache.size(); ++i) {
    if (g_encoder_cache[i].last_used < lru->last_used) lru = &g_encoder_cache[i];
  }
  return lru;
}

// SAM 3 caches. The vision encoder (~0.4 s on a mid-range GPU, much longer on the CPU)
// is the dominant cost, and the interactive review re-runs only the prompt decoder with
// new exemplar boxes, so the four FPN outputs of the last images are kept (as float32,
// whatever the graph's precision; ~117 MB per 1008 x 1008 image, hence the small
// default of 2, PLIMAN_SAM3_CACHE to change it). Text features are tiny and are kept
// per (text encoder, token ids).
struct Sam3VisionFeatures {
  bool valid = false;
  uint64_t tensor_hash = 0;
  size_t tensor_size = 0;
  std::string path;
  std::vector<float> feat[4];          // fpn_feat_0, fpn_feat_1, fpn_feat_2, fpn_pos_2
  std::vector<int64_t> dims[4];
  bool has_tracker = false;
  std::vector<float> tracker_feat[3];  // embedding, high0, high1
  std::vector<int64_t> tracker_dims[3];
  uint64_t last_used = 0;
};
struct Sam3TextFeatures {
  std::vector<float> feat;
  std::vector<int64_t> feat_dims;
  std::vector<int64_t> mask;           // 0/1, converted to the decoder's mask type
  std::vector<int64_t> mask_dims;
  uint64_t last_used = 0;
};
static std::vector<Sam3VisionFeatures> g_sam3_vision_cache;
static std::map<std::string, Sam3TextFeatures> g_sam3_text_cache;
static uint64_t g_sam3_tick = 0;

static void sam3_cache_clear() {
  g_sam3_vision_cache.clear();
  g_sam3_text_cache.clear();
  g_sam3_tick = 0;
}

static void encoder_cache_clear() {
  g_encoder_cache.clear();
  g_encoder_tick = 0;
  sam3_cache_clear();
}

// Runs the SAM 2.1 image encoder for `img_values`, or reuses cached features when the
// same tensor has already been encoded by this process. Shared by every SAM runner
// (point/box prompting, Grounded-SAM box batches, PerSAM exemplar matching), so a
// second call on the same image -- a different text prompt, a different exemplar click,
// or a Grounded-SAM pass followed by a PerSAM pass -- skips the backbone entirely,
// which is the dominant cost of all three.
//
// On success `enc_outputs` holds {high_res_feats_0, high_res_feats_1, image_embed},
// which the caller releases as usual. `*out_input_tensor` is non-NULL only when the
// encoder actually ran, and must be released too.
static bool sam2_encode_cached(const OrtApi* ort,
                               OrtSession* session_enc,
                               OrtMemoryInfo* mem_info,
                               OrtRunOptions* run_options,
                               const std::string& enc_path,
                               const std::vector<float>& img_values,
                               OrtValue* enc_outputs[3],
                               OrtValue** out_input_tensor,
                               std::string* err_msg,
                               uint64_t* out_hash = NULL) {
  static const int64_t hr0_shape[4] = { 1, 32, 256, 256 };
  static const int64_t hr1_shape[4] = { 1, 64, 128, 128 };
  static const int64_t embed_shape[4] = { 1, 256, 64, 64 };
  const size_t n = img_values.size();

  if (out_input_tensor) *out_input_tensor = NULL;
  enc_outputs[0] = enc_outputs[1] = enc_outputs[2] = NULL;

  const uint64_t h = hash_bytes64(img_values.data(), n * sizeof(float));
  if (out_hash) *out_hash = h;
  CachedEncoderFeatures* hit = encoder_cache_find(enc_path, h, n);
  if (hit != NULL) {
    (void)ort->CreateTensorWithDataAsOrtValue(
      mem_info, hit->hr0.data(), hit->hr0.size() * sizeof(float),
      hr0_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &enc_outputs[0]);
    (void)ort->CreateTensorWithDataAsOrtValue(
      mem_info, hit->hr1.data(), hit->hr1.size() * sizeof(float),
      hr1_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &enc_outputs[1]);
    (void)ort->CreateTensorWithDataAsOrtValue(
      mem_info, hit->embed.data(), hit->embed.size() * sizeof(float),
      embed_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &enc_outputs[2]);
    return true;
  }

  const int64_t img_shape[4] = { 1, 3, 1024, 1024 };
  OrtValue* in_t = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    mem_info, (void*)img_values.data(), n * sizeof(float),
    img_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_t);
  if (out_input_tensor) *out_input_tensor = in_t;

  const char* enc_in_names[] = { "image" };
  const char* enc_out_names[] = { "high_res_feats_0", "high_res_feats_1", "image_embed" };
  OrtStatus* st = ort->Run(session_enc, run_options, enc_in_names,
                           (const OrtValue* const*)&in_t, 1,
                           enc_out_names, 3, enc_outputs);
  if (st != NULL) {
    if (err_msg) *err_msg = ort->GetErrorMessage(st);
    ort->ReleaseStatus(st);
    return false;
  }

  float* p_hr0 = NULL;
  float* p_hr1 = NULL;
  float* p_emb = NULL;
  (void)ort->GetTensorMutableData(enc_outputs[0], (void**)&p_hr0);
  (void)ort->GetTensorMutableData(enc_outputs[1], (void**)&p_hr1);
  (void)ort->GetTensorMutableData(enc_outputs[2], (void**)&p_emb);
  if (p_hr0 && p_hr1 && p_emb) {
    CachedEncoderFeatures* slot = encoder_cache_slot();
    slot->hr0.assign(p_hr0, p_hr0 + (size_t)1 * 32 * 256 * 256);
    slot->hr1.assign(p_hr1, p_hr1 + (size_t)1 * 64 * 128 * 128);
    slot->embed.assign(p_emb, p_emb + (size_t)1 * 256 * 64 * 64);
    slot->tensor_hash = h;
    slot->tensor_size = n;
    slot->enc_path = enc_path;
    slot->last_used = ++g_encoder_tick;
    slot->valid = true;
  }
  return true;
}

// SAM 2.1 decoder runner that binds the three image-feature inputs once per image
// (OrtIoBinding) and only rebinds the small prompt tensors for each batch.
//
// Plain Run() uploads every input on every call, so on a GPU session the ~21 MB of
// encoder features (image_embed + high_res_feats_0/1) crossed the bus once per prompt
// batch; IoBinding copies a CPU input to the provider's device when it is bound, so the
// features now cross once per image. Outputs are bound to CPU memory and read exactly as
// before. Considered only for GPU decoder sessions (CPU sessions see no copy to save).
// When binding fails for any reason `ok()` is false and callers fall back to Run().
//
// Opt-in (PLIMAN_SAM_IOBINDING=1). Measured on a GTX 1650, 1985 x 1025 image with more
// than one 32-prompt batch, encoder features cached, results identical to Run():
//   DirectML  0.61 s with binding vs 0.61-0.66 s without
//   CUDA      0.50 s with binding vs 0.48-0.50 s without
// i.e. no measurable gain on either provider at this feature size, so the default stays
// with plain Run(). It is kept for GPUs behind slower links (eGPU, PCIe x4), where the
// per-batch upload weighs more.
struct SamDecoderBinding {
  const OrtApi* ort = NULL;
  OrtIoBinding* binding = NULL;
  OrtSession* session = NULL;
  OrtMemoryInfo* out_mem = NULL;
  bool ready = false;

  static bool enabled() {
    const char* ev = std::getenv("PLIMAN_SAM_IOBINDING");
    return ev != NULL && (ev[0] == '1' || ev[0] == 't' || ev[0] == 'T');
  }

  SamDecoderBinding(const OrtApi* api, OrtSession* sess, OrtValue* const enc_outputs[3],
                    OrtMemoryInfo* cpu_mem) : ort(api), session(sess), out_mem(cpu_mem) {
    if (!enabled() || ort == NULL || session == NULL || cpu_mem == NULL) return;
    if (ort->CreateIoBinding(session, &binding) != NULL || binding == NULL) { binding = NULL; return; }
    const char* names[3] = { "image_embed", "high_res_feats_0", "high_res_feats_1" };
    const OrtValue* vals[3] = { enc_outputs[2], enc_outputs[0], enc_outputs[1] };
    for (int i = 0; i < 3; ++i) {
      OrtStatus* st = ort->BindInput(binding, names[i], vals[i]);
      if (st != NULL) { ort->ReleaseStatus(st); return; }
    }
    ready = true;
  }

  bool ok() const { return ready; }

  // Same contract as Run(): on success out[0] = masks, out[1] = iou_predictions (the
  // caller releases both) and NULL is returned; otherwise the error status.
  OrtStatus* run(OrtRunOptions* run_options, OrtValue* pts, OrtValue* lbl,
                 OrtValue* mask_in, OrtValue* has_mask, OrtValue* out[2]) {
    out[0] = out[1] = NULL;
    OrtStatus* st = NULL;
    // Fresh output buffers for every batch. Letting the binding reuse the previous
    // batch's outputs was ~25% faster on DirectML but returned wrong masks there (one
    // instance lost on a 1985 x 1025 grain image), so it is never done.
    ort->ClearBoundOutputs(binding);
    if ((st = ort->BindOutputToDevice(binding, "masks", out_mem)) != NULL) return st;
    if ((st = ort->BindOutputToDevice(binding, "iou_predictions", out_mem)) != NULL) return st;
    if ((st = ort->BindInput(binding, "point_coords", pts)) != NULL) return st;
    if ((st = ort->BindInput(binding, "point_labels", lbl)) != NULL) return st;
    if ((st = ort->BindInput(binding, "mask_input", mask_in)) != NULL) return st;
    if ((st = ort->BindInput(binding, "has_mask_input", has_mask)) != NULL) return st;
    // Device uploads triggered by BindInput may be asynchronous on some providers.
    if (g_ort_api_version >= 14 && (st = ort->SynchronizeBoundInputs(binding)) != NULL) return st;
    if ((st = ort->RunWithBinding(session, run_options, binding)) != NULL) return st;
    if (g_ort_api_version >= 14 && (st = ort->SynchronizeBoundOutputs(binding)) != NULL) return st;
    OrtAllocator* alloc = NULL;
    if ((st = ort->GetAllocatorWithDefaultOptions(&alloc)) != NULL) return st;
    OrtValue** vals = NULL;
    size_t n = 0;
    if ((st = ort->GetBoundOutputValues(binding, alloc, &vals, &n)) != NULL) return st;
    if (vals != NULL && n >= 2) {
      out[0] = vals[0];
      out[1] = vals[1];
      for (size_t k = 2; k < n; ++k) ort->ReleaseValue(vals[k]);
    } else if (vals != NULL) {
      for (size_t k = 0; k < n; ++k) ort->ReleaseValue(vals[k]);
    }
    if (vals != NULL) alloc->Free(alloc, vals);
    if (out[0] == NULL || out[1] == NULL) {
      if (out[0]) ort->ReleaseValue(out[0]);
      if (out[1]) ort->ReleaseValue(out[1]);
      out[0] = out[1] = NULL;
      return ort->CreateStatus(ORT_FAIL, "IoBinding returned no decoder outputs");
    }
    return NULL;
  }

  ~SamDecoderBinding() {
    if (binding != NULL) ort->ReleaseIoBinding(binding);
  }
};

// ------------------------------------------------------------------------------------
// YOLO inference prefetch (video pipeline, OPTIMIZATION_PLAN 6.1)
//
// yolo_prefetch_cpp(frame) preprocesses the *next* frame on the R thread and starts the
// ONNX Runtime Run() for it on a worker std::thread, while R tracks, draws and encodes the
// current frame. The next run_yolo_cpp() call on that same frame (same model and
// settings, byte-identical pixels verified by a full 64-bit hash) takes the finished
// outputs instead of preprocessing and running again, and then post-processes them with
// the unchanged code path: results are identical by construction. Any mismatch discards
// the prefetched outputs and the call runs synchronously as before.
//
// The worker thread touches no R object: it only reads the float input owned by the slot
// and the session, which cannot be released meanwhile because every session eviction /
// cache flush joins the worker first (yolo_prefetch_discard()).
// ------------------------------------------------------------------------------------
struct YoloPrefetch {
  bool active = false;
  std::thread worker;
  // request identity
  std::string model_path;
  int num_threads = 0;
  bool use_gpu = false;
  int device_id = -1;
  int target_size = 0;
  uint64_t src_hash = 0;
  size_t src_bytes = 0;
  int src_dims[3] = { 0, 0, 0 };
  // preprocessing outputs
  std::vector<float> input;
  std::vector<uint16_t> input_fp16;
  int64_t in_w = 0, in_h = 0;
  int orig_w = 0, orig_h = 0;
  double gain = 1.0, pad_x = 0.0, pad_y = 0.0;
  // run state
  OrtSession* session = NULL;
  OrtValue* in_tensor = NULL;
  OrtRunOptions* run_options = NULL;
  std::vector<OrtValue*> outputs;
  OrtStatus* status = NULL;
  // statistics (exposed by yolo_prefetch_stats_cpp)
  uint64_t n_submitted = 0, n_used = 0, n_discarded = 0;
};
static YoloPrefetch g_yolo_prefetch;

static void yolo_prefetch_join() {
  if (g_yolo_prefetch.worker.joinable()) g_yolo_prefetch.worker.join();
}

// Waits for a pending prefetch and releases everything it produced.
static void yolo_prefetch_discard() {
  YoloPrefetch& pf = g_yolo_prefetch;
  yolo_prefetch_join();
  if (!pf.active) return;
  const OrtApi* ort = g_ort_api;
  if (ort != NULL) {
    for (size_t k = 0; k < pf.outputs.size(); ++k) if (pf.outputs[k]) ort->ReleaseValue(pf.outputs[k]);
    if (pf.status) ort->ReleaseStatus(pf.status);
    if (pf.in_tensor) ort->ReleaseValue(pf.in_tensor);
    if (pf.run_options) ort->ReleaseRunOptions(pf.run_options);
  }
  pf.outputs.clear();
  pf.status = NULL;
  pf.in_tensor = NULL;
  pf.run_options = NULL;
  pf.session = NULL;
  pf.active = false;
  pf.n_discarded++;
}

static void evict_cached_session_by_key(const OrtApi* ort, const std::string& key) {
  // a prefetched Run may still be using this session
  yolo_prefetch_discard();
  auto it = g_session_cache.find(key);
  if (it != g_session_cache.end()) {
    CachedSession& cs = it->second;
    if (cs.session) {
      g_session_meta_by_ptr.erase(cs.session);
      ort->ReleaseSession(cs.session);
    }
    if (cs.mem_info) ort->ReleaseMemoryInfo(cs.mem_info);
    if (cs.options) ort->ReleaseSessionOptions(cs.options);
    g_session_cache.erase(it);
  }
  g_session_meta.erase(key);
  for (auto it_lru = g_session_lru_order.begin(); it_lru != g_session_lru_order.end(); ++it_lru) {
    if (*it_lru == key) {
      g_session_lru_order.erase(it_lru);
      break;
    }
  }
}

// GPU memory pressure (DirectML on small GPUs).
//
// Measured on a 4 GB GTX 1650: a YOLO session built while Grounding DINO + SAM 2.1 +
// YOLO26x were resident (process usage 4513 MB for a 2812 MB budget) ran at 318-390
// ms/call, and still 219-224 ms after those models were released, because WDDM had
// placed part of its allocations in system memory; rebuilt with memory available it
// ran at 72 ms (45 ms with nothing else loaded). Hence:
//   * before a GPU session is built, sessions idle for >= 2 s are released (least
//     recently used first) while usage exceeds 80% of the budget -- sessions taken in
//     the same call (encoder + decoder) are never idle that long;
//   * a session still built over budget is marked and rebuilt on a later use, once
//     usage is back under 80% of the budget (checked at most every 5 s).
// Disable with PLIMAN_VRAM_GUARD=0.
static bool vram_guard_enabled() {
  const char* ev = std::getenv("PLIMAN_VRAM_GUARD");
  return !(ev != NULL && (ev[0] == '0' || ev[0] == 'f' || ev[0] == 'F'));
}

static const double kVramSoftLimit = 0.80;

// Returns true when usage is (now) within the soft limit; false when no measurement
// is available or the limit could not be reached.
static bool relieve_vram_pressure(const OrtApi* ort, int adapter_id, const std::string& keep_key,
                                  double* usage_out = NULL, double* budget_out = NULL) {
#ifdef _WIN32
  double u = 0.0, b = 0.0;
  if (!dxgi_vram_usage(adapter_id, &u, &b) || b <= 0.0) return false;
  const auto now = std::chrono::steady_clock::now();
  while (u > kVramSoftLimit * b) {
    std::string victim;
    for (size_t i = 0; i < g_session_lru_order.size(); ++i) {   // oldest first
      const std::string& k = g_session_lru_order[i];
      if (k == keep_key) continue;
      auto mit = g_session_meta.find(k);
      if (mit == g_session_meta.end() || !mit->second || !mit->second->is_gpu) continue;
      if (std::chrono::duration_cast<std::chrono::milliseconds>(now - mit->second->last_used_time).count() < 2000) continue;
      victim = k;
      break;
    }
    if (victim.empty()) break;
    evict_cached_session_by_key(ort, victim);
    if (!dxgi_vram_usage(adapter_id, &u, &b) || b <= 0.0) return false;
  }
  if (usage_out) *usage_out = u;
  if (budget_out) *budget_out = b;
  return u <= kVramSoftLimit * b;
#else
  (void)ort; (void)adapter_id; (void)keep_key; (void)usage_out; (void)budget_out;
  return false;
#endif
}

struct CachedIOShape {
  bool dynamic = true;
  bool batch_dynamic = false;
  int expected_w = 640;
  int expected_h = 640;
  int64_t file_mtime = 0;
  int64_t file_size = 0;
};
static std::map<std::string, CachedIOShape> g_io_shape_cache;

// Portable bitwise IEEE 754 float32 <-> float16 (half-precision) converters
static inline uint16_t float_to_half(float f) {
  uint32_t x;
  std::memcpy(&x, &f, sizeof(float));
  uint32_t sign = (x >> 16) & 0x8000;
  int32_t exp = ((x >> 23) & 0xff) - 127 + 15;
  uint32_t mant = x & 0x7fffff;
  if (exp <= 0) {
    if (exp < -10) return (uint16_t)sign;
    mant = (mant | 0x800000) >> (1 - exp);
    return (uint16_t)(sign | (mant >> 13));
  } else if (exp >= 31) {
    return (uint16_t)(sign | 0x7c00);
  }
  return (uint16_t)(sign | (exp << 10) | (mant >> 13));
}

static inline float half_to_float(uint16_t h) {
  uint32_t sign = (uint32_t)(h & 0x8000) << 16;
  int32_t exp = (h >> 10) & 0x1f;
  uint32_t mant = h & 0x3ff;
  if (exp == 0) {
    if (mant == 0) {
      float zero = 0.0f;
      if (sign) { uint32_t neg = sign; std::memcpy(&zero, &neg, sizeof(float)); }
      return zero;
    }
    while (!(mant & 0x400)) { mant <<= 1; exp--; }
    exp++;
    mant &= ~0x400;
  } else if (exp == 31) {
    exp = 255;
  } else {
    exp = exp - 15 + 127;
  }
  uint32_t x = sign | ((uint32_t)exp << 23) | (mant << 13);
  float f;
  std::memcpy(&f, &x, sizeof(float));
  return f;
}

static void yolo_graph_clear();

static void clear_onnx_sessions_internal() {
  if (g_ort_api == NULL) return;
  yolo_prefetch_discard();
  yolo_graph_clear();
  encoder_cache_clear();
  g_io_shape_cache.clear();
  dense_zncc_clear_cache();
  for (auto& pair : g_session_cache) {
    CachedSession& cs = pair.second;
    if (cs.session) g_ort_api->ReleaseSession(cs.session);
    if (cs.mem_info) g_ort_api->ReleaseMemoryInfo(cs.mem_info);
    if (cs.options) g_ort_api->ReleaseSessionOptions(cs.options);
  }
  g_session_cache.clear();
  g_session_meta.clear();
  g_session_meta_by_ptr.clear();
  g_session_lru_order.clear();
  if (g_ort_env) {
    g_ort_api->ReleaseEnv(g_ort_env);
    g_ort_env = NULL;
  }
}

static OrtEnv* ensure_global_env(const OrtApi* ort) {
  if (g_ort_env == NULL) {
    OrtStatus* st = ort->CreateEnv(ORT_LOGGING_LEVEL_ERROR, "pliman_onnx", &g_ort_env);
    if (st != NULL) {
      std::string msg = ort->GetErrorMessage(st);
      ort->ReleaseStatus(st);
      g_ort_env = NULL;
      Rcpp::stop("Failed to create ONNX Runtime environment: " + msg);
    }
  }
  return g_ort_env;
}

static inline void ort_ignore_status(const OrtApi* ort, OrtStatus* st) {
  if (st != NULL) ort->ReleaseStatus(st);
}

// Builds session options shared by the GPU and CPU-fallback paths.
// Thread spinning follows ONNX Runtime's default; set the environment variable
// PLIMAN_ORT_SPIN=0 to stop idle ORT workers from busy-waiting between runs (useful when
// several R processes share the CPU).
static OrtSessionOptions* make_session_options(const OrtApi* ort, int num_threads, bool gpu_mode) {
  OrtSessionOptions* opts = NULL;
  ort_ignore_status(ort, ort->CreateSessionOptions(&opts));
  if (opts == NULL) Rcpp::stop("Failed to create ONNX session options.");
  if (num_threads > 0) {
    ort_ignore_status(ort, ort->SetIntraOpNumThreads(opts, num_threads));
  }
  ort_ignore_status(ort, ort->SetInterOpNumThreads(opts, 1));
  ort_ignore_status(ort, ort->SetSessionGraphOptimizationLevel(opts, ORT_ENABLE_ALL));
  ort_ignore_status(ort, ort->SetSessionLogSeverityLevel(opts, ORT_LOGGING_LEVEL_ERROR));
  ort_ignore_status(ort, ort->SetSessionExecutionMode(opts, ORT_SEQUENTIAL));
  if (!ort_spinning_enabled()) {
    ort_ignore_status(ort, ort->AddSessionConfigEntry(opts, "session.intra_op.allow_spinning", "0"));
    ort_ignore_status(ort, ort->AddSessionConfigEntry(opts, "session.inter_op.allow_spinning", "0"));
  }
  ort_ignore_status(ort, ort->AddSessionConfigEntry(opts, "session.set_denormal_as_zero", "1"));
  if (gpu_mode) {
    ort_ignore_status(ort, ort->DisableMemPattern(opts));
  } else {
    ort_ignore_status(ort, ort->EnableCpuMemArena(opts));
    ort_ignore_status(ort, ort->EnableMemPattern(opts));
  }
  return opts;
}

static void populate_session_metadata(const OrtApi* ort, OrtSession* session, SessionMeta& m) {
  OrtAllocator* allocator = NULL;
  ort_ignore_status(ort, ort->GetAllocatorWithDefaultOptions(&allocator));
  size_t n_in = 0, n_out = 0;
  ort_ignore_status(ort, ort->SessionGetInputCount(session, &n_in));
  ort_ignore_status(ort, ort->SessionGetOutputCount(session, &n_out));
  m.in_names_str.assign(n_in, std::string());
  m.out_names_str.assign(n_out, std::string());
  m.in_types.assign(n_in, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT);
  m.in_dims.assign(n_in, std::vector<int64_t>());
  for (size_t i = 0; i < n_in; ++i) {
    char* name = NULL;
    ort_ignore_status(ort, ort->SessionGetInputName(session, i, allocator, &name));
    m.in_names_str[i] = std::string(name ? name : "input");
    if (name) allocator->Free(allocator, name);
    OrtTypeInfo* ti = NULL;
    if (ort->SessionGetInputTypeInfo(session, i, &ti) == NULL && ti != NULL) {
      const OrtTensorTypeAndShapeInfo* si = NULL;
      if (ort->CastTypeInfoToTensorInfo(ti, &si) == NULL && si != NULL) {
        ONNXTensorElementDataType et = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
        ort_ignore_status(ort, ort->GetTensorElementType(si, &et));
        m.in_types[i] = et;
        size_t nd = 0;
        ort_ignore_status(ort, ort->GetDimensionsCount(si, &nd));
        m.in_dims[i].assign(nd, 0);
        if (nd > 0) ort_ignore_status(ort, ort->GetDimensions(si, m.in_dims[i].data(), nd));
      }
      ort->ReleaseTypeInfo(ti);
    }
  }
  for (size_t i = 0; i < n_out; ++i) {
    char* name = NULL;
    ort_ignore_status(ort, ort->SessionGetOutputName(session, i, allocator, &name));
    m.out_names_str[i] = std::string(name ? name : "output");
    if (name) allocator->Free(allocator, name);
  }
  m.in_names.resize(n_in);
  m.out_names.resize(n_out);
  for (size_t i = 0; i < n_in; ++i) m.in_names[i] = m.in_names_str[i].c_str();
  for (size_t i = 0; i < n_out; ++i) m.out_names[i] = m.out_names_str[i].c_str();
  m.in_elem_type = (n_in > 0) ? m.in_types[0] : ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  m.batch_dynamic = (n_in > 0 && !m.in_dims[0].empty() && m.in_dims[0][0] <= 0);
  m.spatial_dynamic = true;
  if (n_in > 0 && m.in_dims[0].size() >= 4) {
    m.spatial_dynamic = (m.in_dims[0][2] <= 0 || m.in_dims[0][3] <= 0);
  }
}

// One dummy Run on freshly created GPU sessions with fully static input shapes, so
// DirectML shader compilation and allocation happen at load time instead of inflating
// the first real inference (first video frame, first benchmark iteration).
static void warmup_session(const OrtApi* ort, OrtSession* session, OrtMemoryInfo* mem_info, SessionMeta& m) {
  if (m.in_names.size() != 1 || m.in_dims.empty()) return;
  const std::vector<int64_t>& d = m.in_dims[0];
  if (d.empty()) return;
  size_t n = 1;
  for (size_t k = 0; k < d.size(); ++k) {
    if (d[k] <= 0) return;
    n *= (size_t)d[k];
  }
  if (n == 0 || n > (size_t)64 * 1024 * 1024) return;
  OrtValue* in_t = NULL;
  std::vector<float> zf;
  std::vector<uint16_t> zh;
  OrtStatus* st = NULL;
  if (m.in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) {
    zf.assign(n, 0.0f);
    st = ort->CreateTensorWithDataAsOrtValue(mem_info, zf.data(), n * sizeof(float), d.data(), d.size(),
                                             ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_t);
  } else if (m.in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    zh.assign(n, 0);
    st = ort->CreateTensorWithDataAsOrtValue(mem_info, zh.data(), n * sizeof(uint16_t), d.data(), d.size(),
                                             ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &in_t);
  } else {
    return;
  }
  if (st != NULL || in_t == NULL) { ort_ignore_status(ort, st); return; }
  std::vector<OrtValue*> outs(m.out_names.size(), (OrtValue*)NULL);
  st = ort->Run(session, NULL, m.in_names.data(), (const OrtValue* const*)&in_t, 1,
                m.out_names.data(), m.out_names.size(), outs.data());
  if (st == NULL) m.warmed_up = true;
  ort_ignore_status(ort, st);
  for (size_t k = 0; k < outs.size(); ++k) if (outs[k]) ort->ReleaseValue(outs[k]);
  ort->ReleaseValue(in_t);
}

// Cached element type of input `idx` (avoids SessionGetInputTypeInfo on every call).
static ONNXTensorElementDataType session_input_type(const OrtApi* ort, OrtSession* session, size_t idx = 0) {
  auto it_meta = g_session_meta_by_ptr.find(session);
  if (it_meta != g_session_meta_by_ptr.end() && it_meta->second != NULL &&
      idx < it_meta->second->in_types.size()) {
    return it_meta->second->in_types[idx];
  }
  ONNXTensorElementDataType et = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  OrtTypeInfo* ti = NULL;
  if (ort->SessionGetInputTypeInfo(session, idx, &ti) == NULL && ti != NULL) {
    const OrtTensorTypeAndShapeInfo* si = NULL;
    if (ort->CastTypeInfoToTensorInfo(ti, &si) == NULL && si != NULL) {
      OrtStatus* st = ort->GetTensorElementType(si, &et);
      if (st) ort->ReleaseStatus(st);
    }
    ort->ReleaseTypeInfo(ti);
  }
  return et;
}

// Parallel conversion of an R numeric/integer/logical/raw vector into a float buffer.
// Replaces the single-threaded `(float)tensor_vec[i]` loops of the individual runners.
static void sexp_to_float(SEXP x, std::vector<float>& out, size_t n = (size_t)-1, float raw_scale = 1.0f) {
  size_t len = (size_t)Rf_xlength(x);
  if (n == (size_t)-1) n = len;
  out.resize(n);
  if (n > len) std::fill(out.begin() + len, out.end(), 0.0f);
  float* o = out.data();
  const int64_t nn = (int64_t)std::min(n, len);
  switch (TYPEOF(x)) {
  case REALSXP: {
    const double* p = REAL(x);
    #pragma omp parallel for schedule(static) if(nn > 65536)
    for (int64_t i = 0; i < nn; ++i) o[i] = (float)p[i];
    break;
  }
  case INTSXP:
  case LGLSXP: {
    const int* p = (TYPEOF(x) == INTSXP) ? INTEGER(x) : LOGICAL(x);
    #pragma omp parallel for schedule(static) if(nn > 65536)
    for (int64_t i = 0; i < nn; ++i) o[i] = (float)p[i];
    break;
  }
  case RAWSXP: {
    const Rbyte* p = RAW(x);
    #pragma omp parallel for schedule(static) if(nn > 65536)
    for (int64_t i = 0; i < nn; ++i) o[i] = (float)p[i] * raw_scale;
    break;
  }
  default:
    Rcpp::stop("sexp_to_float: unsupported vector type.");
  }
}

static void float_vec_to_half(const std::vector<float>& in, std::vector<uint16_t>& out) {
  out.resize(in.size());
  const int64_t nn = (int64_t)in.size();
  const float* p = in.data();
  uint16_t* o = out.data();
  #pragma omp parallel for schedule(static) if(nn > 65536)
  for (int64_t i = 0; i < nn; ++i) o[i] = float_to_half(p[i]);
}

static CachedSession get_or_create_cached_session(
    const OrtApi* ort,
    const std::string& model_path,
    int num_threads,
    bool use_gpu = false,
    int device_id = -1
) {
  int actual_device_id = -1;
#ifdef _WIN32
  if (use_gpu) {
    actual_device_id = (device_id >= 0) ? device_id : find_best_gpu_id();
  }
#endif

  int64_t cur_mtime = 0, cur_size = 0;

  // The provider preference and profiling switch are part of the key, so changing them
  // mid-session builds a new session instead of silently reusing one created under the
  // previous setting. The default ("auto", no profiling) keeps the historical key.
  const std::string gpu_pref = use_gpu ? resolve_gpu_provider_pref() : std::string("cpu");
  const std::string profile_prefix = env_string("PLIMAN_ORT_PROFILE");
  const std::string opt_cache_dir = use_gpu ? std::string() : env_string("PLIMAN_ORT_OPT_CACHE");
  std::string key = model_path + "_th_" + std::to_string(num_threads) +
                    (use_gpu ? ("_gpu_" + std::to_string(actual_device_id)) : "_cpu");
  if (use_gpu && gpu_pref != "auto") key += "_" + gpu_pref;
  if (!profile_prefix.empty()) key += "_prof";
  if (use_gpu && env_flag_on("PLIMAN_CUDA_NHWC")) key += "_nhwc";
  auto it = g_session_cache.find(key);
  if (it != g_session_cache.end()) {
    auto now_t = std::chrono::steady_clock::now();
    bool should_stat = (it->second.last_stat_time.time_since_epoch().count() == 0) ||
                       (std::chrono::duration_cast<std::chrono::seconds>(now_t - it->second.last_stat_time).count() >= 2);
    if (should_stat) {
      it->second.last_stat_time = now_t;
      get_file_stat(model_path, cur_mtime, cur_size);
      if (cur_mtime != 0 && (it->second.file_mtime != cur_mtime || it->second.file_size != cur_size)) {
        // Model file changed on disk: drop every cached variant of this path.
        std::vector<std::string> stale_keys;
        std::string prefix = model_path + "_th_";
        for (const auto& pair : g_session_cache) {
          if (pair.first.rfind(prefix, 0) == 0) stale_keys.push_back(pair.first);
        }
        for (const auto& sk : stale_keys) evict_cached_session_by_key(ort, sk);
        g_io_shape_cache.erase(model_path);
        goto create_session;
      }
    }
    if (it->second.meta != NULL && it->second.meta->retry_gpu &&
        std::chrono::steady_clock::now() >= it->second.meta->retry_gpu_at) {
      // CPU fallback of a GPU session that failed to build: try the GPU again.
      evict_cached_session_by_key(ort, key);
      goto create_session;
    }
    if (it->second.meta != NULL && it->second.meta->vram_pressured && vram_guard_enabled() &&
        std::chrono::steady_clock::now() >= it->second.meta->vram_check_at) {
      // Built over the VRAM budget (partly in system memory): rebuild once there is room.
      bool room = false;
#ifdef _WIN32
      {
        double vu = 0.0, vb = 0.0;
        room = dxgi_vram_usage(actual_device_id, &vu, &vb) && vb > 0.0 && vu <= kVramSoftLimit * vb;
      }
#endif
      if (room) {
        evict_cached_session_by_key(ort, key);
        goto create_session;
      }
      it->second.meta->vram_check_at = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    }
    if (g_session_lru_order.empty() || g_session_lru_order.back() != key) {
      for (auto it_lru = g_session_lru_order.begin(); it_lru != g_session_lru_order.end(); ++it_lru) {
        if (*it_lru == key) {
          g_session_lru_order.erase(it_lru);
          break;
        }
      }
      g_session_lru_order.push_back(key);
    }
    if (it->second.meta) {
      it->second.meta->last_used = ++g_session_tick;
      it->second.meta->last_used_time = std::chrono::steady_clock::now();
    }
    return it->second;
  } else {
    get_file_stat(model_path, cur_mtime, cur_size);
  }

create_session:

  // LRU eviction only. Variants of the same model with different thread counts or devices
  // may coexist (e.g. the PerSAM decoder at 1 CPU thread next to SAM2 on the GPU), which
  // avoids recreating multi-second sessions when callers alternate settings.
  while (g_session_cache.size() >= resolve_max_sessions() && !g_session_lru_order.empty()) {
    std::string lru_key = g_session_lru_order.front();
    evict_cached_session_by_key(ort, lru_key);
  }

  // Make room on the GPU first: a session built over the VRAM budget stays slow.
  const int dxgi_adapter_id = actual_device_id;
  if (use_gpu && vram_guard_enabled()) {
    (void)relieve_vram_pressure(ort, dxgi_adapter_id, key);
  }

  CachedSession cs;
  cs.env = ensure_global_env(ort);
  const auto t_create0 = std::chrono::steady_clock::now();
  cs.options = make_session_options(ort, num_threads, false);

  // DXGI adapter index for DirectML; CUDA ordinals are numbered independently (an
  // integrated GPU is DXGI adapter 0 on hybrid laptops but has no CUDA ordinal), so CUDA
  // and TensorRT use the explicit device_id when given and device 0 otherwise.
  const int cuda_device_id = (device_id >= 0) ? device_id : 0;
  std::string provider_used;
  std::string provider_err;
  if (use_gpu) {
    provider_used = append_gpu_provider(ort, cs.options, gpu_pref, actual_device_id,
                                        cuda_device_id, &provider_err);
  }
  bool gpu_ok = !provider_used.empty();
  if (provider_used == "cuda" || provider_used == "tensorrt") actual_device_id = cuda_device_id;

  bool fell_back = false;
  if (use_gpu && !gpu_ok) {
    // GPU requested but no GPU execution provider could be attached: rebuild clean CPU
    // options (memory pattern on) instead of running the CPU EP with GPU-tuned options.
    ort->ReleaseSessionOptions(cs.options);
    cs.options = make_session_options(ort, num_threads, false);
    fell_back = true;
  }

  if (!profile_prefix.empty()) {
    // One JSON trace per session, written when the session is released (cache eviction
    // or pliman_clear_sessions()). It lists the provider that ran every node, which is
    // how CPU fallbacks inside a "GPU" session are found.
    std::string stem = profile_prefix + "_" + path_basename(model_path) + "_" +
                       (provider_used.empty() ? std::string("cpu") : provider_used);
#ifdef _WIN32
    std::wstring wstem = utf8_to_wide(stem);
    ort_ignore_status(ort, ort->EnableProfiling(cs.options, wstem.c_str()));
#else
    ort_ignore_status(ort, ort->EnableProfiling(cs.options, stem.c_str()));
#endif
  }

  // Optimized-graph disk cache (CPU sessions only). Graph optimization of large models
  // (SAM encoder, Grounding DINO, RMBG) takes a noticeable part of session start-up; the
  // optimized graph is saved once and later sessions load it with optimizations off.
  // The file name encodes size, mtime and runtime API version, so a changed model or a
  // different ONNX Runtime never reuses a stale graph. GPU sessions are excluded because
  // a graph optimized for one execution provider may contain provider-specific nodes.
  std::string load_path = model_path;
  std::string opt_target, opt_tmp;
  std::string graph_cache_state = "off";
  if (!opt_cache_dir.empty() && !use_gpu && !file_exists_utf8(model_path + ".data") &&
      !file_exists_utf8(model_path + "_data")) {
    if (cur_mtime == 0) get_file_stat(model_path, cur_mtime, cur_size);
    if (cur_size > 0 && cur_size < (int64_t)1800 * 1024 * 1024) {
      std::string stem = path_basename(model_path);
      if (stem.size() > 5 && lower_copy(stem.substr(stem.size() - 5)) == ".onnx") stem = stem.substr(0, stem.size() - 5);
      opt_target = opt_cache_dir + "/" + stem + "_" + std::to_string((long long)cur_size) + "_" +
                   std::to_string((long long)cur_mtime) + "_api" + std::to_string(g_ort_api_version) +
                   ".opt.onnx";
      if (file_exists_utf8(opt_target)) {
        load_path = opt_target;
        ort_ignore_status(ort, ort->SetSessionGraphOptimizationLevel(cs.options, ORT_DISABLE_ALL));
        graph_cache_state = "hit";
      } else {
        opt_tmp = opt_target + ".tmp" + std::to_string((long long)std::chrono::steady_clock::now().time_since_epoch().count() % 1000000);
#ifdef _WIN32
        std::wstring wtmp = utf8_to_wide(opt_tmp);
        ort_ignore_status(ort, ort->SetOptimizedModelFilePath(cs.options, wtmp.c_str()));
#else
        ort_ignore_status(ort, ort->SetOptimizedModelFilePath(cs.options, opt_tmp.c_str()));
#endif
      }
    }
  }

#ifdef _WIN32
  std::wstring wmodel_path = utf8_to_wide(load_path);
  OrtStatus* status = ort->CreateSession(cs.env, wmodel_path.c_str(), cs.options, &cs.session);
#else
  OrtStatus* status = ort->CreateSession(cs.env, load_path.c_str(), cs.options, &cs.session);
#endif

  if ((status != NULL || !cs.session) && graph_cache_state == "hit") {
    // A cached graph the runtime rejects (truncated file, incompatible build): drop it
    // and load the original model.
    if (status) ort->ReleaseStatus(status);
    status = NULL;
    cs.session = NULL;
    remove_utf8(opt_target);
    ort->ReleaseSessionOptions(cs.options);
    cs.options = make_session_options(ort, num_threads, false);
    graph_cache_state = "off";
    load_path = model_path;
#ifdef _WIN32
    wmodel_path = utf8_to_wide(load_path);
    status = ort->CreateSession(cs.env, wmodel_path.c_str(), cs.options, &cs.session);
#else
    status = ort->CreateSession(cs.env, load_path.c_str(), cs.options, &cs.session);
#endif
  }

  // Test hook: simulate a GPU session that fails to build (VRAM exhausted), so the
  // fallback/retry path can be exercised without actually exhausting the GPU.
  if (status == NULL && cs.session != NULL && use_gpu && gpu_ok &&
      !env_string("PLIMAN_TEST_FAIL_GPU_SESSION").empty()) {
    ort->ReleaseSession(cs.session);
    cs.session = NULL;
    status = ort->CreateStatus(ORT_FAIL, "simulated GPU session failure (PLIMAN_TEST_FAIL_GPU_SESSION)");
  }

  // If GPU session creation failed, gracefully fall back to a CPU session.
  std::string gpu_create_err;
  if ((status != NULL || !cs.session) && use_gpu && gpu_ok) {
    gpu_create_err = status ? ort->GetErrorMessage(status) : "unknown error";
    if (status) ort->ReleaseStatus(status);
    if (cs.options) ort->ReleaseSessionOptions(cs.options);
    cs.session = NULL;
    cs.options = make_session_options(ort, num_threads, false);
    fell_back = true;
#ifdef _WIN32
    status = ort->CreateSession(cs.env, wmodel_path.c_str(), cs.options, &cs.session);
#else
    status = ort->CreateSession(cs.env, load_path.c_str(), cs.options, &cs.session);
#endif
  }

  if (status != NULL || !cs.session) {
    std::string msg = status ? ort->GetErrorMessage(status) : "Unknown error";
    if (status) ort->ReleaseStatus(status);
    if (cs.options) ort->ReleaseSessionOptions(cs.options);
    if (!opt_tmp.empty()) remove_utf8(opt_tmp);
    Rcpp::stop("Failed to create ONNX session for " + model_path + ": " + msg);
  }

  if (!opt_tmp.empty()) {
    // Publish the optimized graph atomically so a concurrent worker never reads a
    // partially written file.
    if (file_exists_utf8(opt_tmp) && rename_utf8(opt_tmp, opt_target)) {
      graph_cache_state = "saved";
    } else {
      remove_utf8(opt_tmp);
    }
  }

  (void)ort->CreateCpuMemoryInfo(OrtArenaAllocator, OrtMemTypeDefault, &cs.mem_info);

  std::unique_ptr<SessionMeta> meta(new SessionMeta());
  meta->key = key;
  meta->model_path = model_path;
  meta->num_threads = num_threads;
  meta->device_id = actual_device_id;
  meta->requested_gpu = use_gpu;
  meta->is_gpu = use_gpu && gpu_ok && !fell_back;
  meta->fell_back_to_cpu = use_gpu && fell_back;
  meta->provider = meta->is_gpu ? provider_used : std::string("cpu");
  meta->graph_cache = graph_cache_state;
  if (meta->fell_back_to_cpu) {
    if (!gpu_create_err.empty()) {
      meta->fallback_reason = "GPU session (" + provider_used + ") failed: " + gpu_create_err;
      meta->retry_gpu = true;
      long retry_s = 30;
      const std::string ev_retry = env_string("PLIMAN_GPU_RETRY_S");
      if (!ev_retry.empty()) {
        long v = std::strtol(ev_retry.c_str(), NULL, 10);
        if (v >= 0 && v <= 86400) retry_s = v;
      }
      meta->retry_gpu_at = std::chrono::steady_clock::now() + std::chrono::seconds(retry_s);
    } else {
      meta->fallback_reason = provider_err.empty()
        ? std::string("no GPU execution provider in this ONNX Runtime library")
        : ("no GPU execution provider could be attached: " + provider_err);
    }
    // A GPU that failed to build the session (e.g. VRAM held by another process) used to
    // leave the model on the CPU silently for the rest of the R session -- a 20 fps
    // video run dropped to 2 fps with no hint. Reported now. A runtime without any GPU
    // provider (CPU builds on Linux/macOS) is only recorded in pliman_session_info().
    if (meta->retry_gpu) {
      Rcpp::warning("ONNX model '%s' requested on the GPU is running on the CPU (%s). The GPU is retried after 30 s; pliman_clear_sessions() retries immediately.",
                    path_basename(model_path).c_str(), meta->fallback_reason.c_str());
    }
  }
  meta->create_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_create0).count();
  meta->last_used = ++g_session_tick;
  meta->last_used_time = std::chrono::steady_clock::now();
#ifdef _WIN32
  if (meta->is_gpu && vram_guard_enabled()) {
    double vu = 0.0, vb = 0.0;
    if (dxgi_vram_usage(dxgi_adapter_id, &vu, &vb) && vb > 0.0 && vu > vb) {
      meta->vram_pressured = true;
      meta->vram_check_at = std::chrono::steady_clock::now() + std::chrono::seconds(5);
    }
  }
#endif
  populate_session_metadata(ort, cs.session, *meta);

  // Feed the IO-shape cache so get_onnx_model_io_shape_cpp() never needs its own lookup.
  if (!meta->in_dims.empty()) {
    CachedIOShape csh;
    const std::vector<int64_t>& d0 = meta->in_dims[0];
    csh.dynamic = meta->spatial_dynamic;
    csh.batch_dynamic = meta->batch_dynamic;
    csh.expected_h = (d0.size() >= 4 && d0[2] > 0) ? (int)d0[2] : 640;
    csh.expected_w = (d0.size() >= 4 && d0[3] > 0) ? (int)d0[3] : 640;
    csh.file_mtime = cur_mtime;
    csh.file_size = cur_size;
    g_io_shape_cache[model_path] = csh;
  }

  if (meta->is_gpu && !meta->spatial_dynamic && !meta->batch_dynamic) {
    warmup_session(ort, cs.session, cs.mem_info, *meta);
  }

  cs.meta = meta.get();
  g_session_meta_by_ptr[cs.session] = meta.get();
  g_session_meta[key] = std::move(meta);
  cs.file_mtime = cur_mtime;
  cs.file_size = cur_size;
  cs.last_stat_time = std::chrono::steady_clock::now();
  g_session_cache[key] = cs;
  g_session_lru_order.push_back(key);
  return cs;
}

// [[Rcpp::export]]
void clear_onnx_sessions_cpp() {
  clear_onnx_sessions_internal();
}

// Releases only the sessions belonging to one model file (all thread-count and device
// variants of it), leaving every other cached session warm. Used to free VRAM between
// the two stages of a composite pipeline -- Grounding DINO then SAM 2.1, say -- without
// the wholesale cache flush that forced both models to be rebuilt on the next image.
// Returns the number of sessions released.
// [[Rcpp::export]]
int onnx_evict_session_cpp(std::string model_path) {
  if (g_ort_api == NULL) return 0;
  const std::string prefix = model_path + "_th_";
  std::vector<std::string> stale;
  for (std::map<std::string, CachedSession>::const_iterator it = g_session_cache.begin();
       it != g_session_cache.end(); ++it) {
    if (it->first.rfind(prefix, 0) == 0) stale.push_back(it->first);
  }
  for (size_t i = 0; i < stale.size(); ++i) {
    evict_cached_session_by_key(g_ort_api, stale[i]);
  }
  g_io_shape_cache.erase(model_path);
  return (int)stale.size();
}

// Makes room on the GPU for a large model before its session is built. Releases the
// GPU sessions of every *other* model (least recently used first, regardless of idle
// time) until at least `need_mb` of the DXGI budget is free. The automatic guard in
// get_or_create_cached_session() only reacts once usage exceeds 80% of the budget and
// does not know how much the next model needs; for a model that alone takes most of
// a small GPU (Mask2Former at 1024 px: ~2.9 GB), the earlier sessions must go first or
// WDDM pages to system memory and Windows resets the device (DXGI 887A0005/6).
// Returns usage/budget after eviction (NA when not measurable: non-Windows or no DXGI),
// the number of sessions released and whether `keep_model_path` is already cached.
// [[Rcpp::export]]
Rcpp::List onnx_reserve_vram_cpp(std::string keep_model_path, double need_mb, int device_id = -1) {
  const std::string prefix = keep_model_path + "_th_";
  bool keep_cached = false;
  for (std::map<std::string, CachedSession>::const_iterator it = g_session_cache.begin();
       it != g_session_cache.end(); ++it) {
    if (it->first.rfind(prefix, 0) == 0) {
      auto mit = g_session_meta.find(it->first);
      if (mit != g_session_meta.end() && mit->second && mit->second->is_gpu) keep_cached = true;
    }
  }
  int evicted = 0;
  double u = NA_REAL, b = NA_REAL;
#ifdef _WIN32
  int id = (device_id >= 0) ? device_id : find_best_gpu_id();
  double uu = 0.0, bb = 0.0;
  if (dxgi_vram_usage(id, &uu, &bb) && bb > 0.0) {
    while (bb - uu < need_mb && g_ort_api != NULL) {
      std::string victim;
      for (size_t i = 0; i < g_session_lru_order.size(); ++i) {   // oldest first
        const std::string& k = g_session_lru_order[i];
        if (k.rfind(prefix, 0) == 0) continue;
        auto mit = g_session_meta.find(k);
        if (mit == g_session_meta.end() || !mit->second || !mit->second->is_gpu) continue;
        victim = k;
        break;
      }
      if (victim.empty()) break;
      evict_cached_session_by_key(g_ort_api, victim);
      evicted++;
      if (!dxgi_vram_usage(id, &uu, &bb) || bb <= 0.0) break;
    }
    u = uu; b = bb;
  }
#else
  (void)device_id; (void)need_mb;
#endif
  return Rcpp::List::create(Rcpp::Named("usage_mb") = u,
                            Rcpp::Named("budget_mb") = b,
                            Rcpp::Named("evicted") = evicted,
                            Rcpp::Named("keep_cached") = keep_cached);
}

// Drops the cached SAM 2.1 encoder features without touching the ONNX sessions.
// [[Rcpp::export]]
void onnx_clear_encoder_cache_cpp() {
  encoder_cache_clear();
}

// Attempts and successes of the FFT-based dense ZNCC backend (@seealso dense_zncc.cpp).
// Lets the regression test assert that the fast path is actually taken rather than
// silently falling back to direct evaluation.
// [[Rcpp::export]]
Rcpp::IntegerVector pliman_zncc_fft_stats_cpp() {
  return Rcpp::IntegerVector::create(
    Rcpp::Named("attempts") = (int)g_zncc_fft_attempts,
    Rcpp::Named("success") = (int)g_zncc_fft_success
  );
}

// Process-wide OpenMP thread default. Exposed for diagnostics and for the regression
// test asserting that a per-call `threads` argument does not mutate it.
// [[Rcpp::export]]
int pliman_omp_max_threads_cpp() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

// [[Rcpp::export]]
int onnx_set_max_sessions_cpp(int n = 0) {
  int prev = (int)resolve_max_sessions();
  if (n >= 1) {
    g_max_sessions = (size_t)n;
    if (g_ort_api != NULL) {
      while (g_session_cache.size() > g_max_sessions && !g_session_lru_order.empty()) {
        std::string lru_key = g_session_lru_order.front();
        evict_cached_session_by_key(g_ort_api, lru_key);
      }
    }
  }
  return prev;
}

// [[Rcpp::export]]
Rcpp::DataFrame onnx_session_info_cpp() {
  size_t n = g_session_lru_order.size();
  Rcpp::CharacterVector key(n), model(n), input_dims(n), provider(n), graph_cache(n), fallback_reason(n);
  Rcpp::NumericVector create_ms(n);
  Rcpp::LogicalVector gpu(n), requested_gpu(n), batch_dynamic(n), spatial_dynamic(n), warmed_up(n), fell_back(n), vram_pressured(n);
  Rcpp::IntegerVector device_id(n), threads(n), n_inputs(n), n_outputs(n), lru_rank(n);
  for (size_t i = 0; i < n; ++i) {
    const std::string& k = g_session_lru_order[n - 1 - i];  // most recently used first
    key[i] = k;
    lru_rank[i] = (int)i + 1;
    auto it = g_session_meta.find(k);
    if (it == g_session_meta.end() || !it->second) {
      model[i] = NA_STRING; input_dims[i] = NA_STRING;
      gpu[i] = NA_LOGICAL; requested_gpu[i] = NA_LOGICAL; batch_dynamic[i] = NA_LOGICAL;
      spatial_dynamic[i] = NA_LOGICAL; warmed_up[i] = NA_LOGICAL; fell_back[i] = NA_LOGICAL;
      device_id[i] = NA_INTEGER; threads[i] = NA_INTEGER; n_inputs[i] = NA_INTEGER; n_outputs[i] = NA_INTEGER;
      provider[i] = NA_STRING; graph_cache[i] = NA_STRING; create_ms[i] = NA_REAL;
      fallback_reason[i] = NA_STRING;
      vram_pressured[i] = NA_LOGICAL;
      continue;
    }
    vram_pressured[i] = it->second->vram_pressured;
    const SessionMeta& m = *it->second;
    model[i] = m.model_path;
    provider[i] = m.provider;
    fallback_reason[i] = m.fallback_reason;
    graph_cache[i] = m.graph_cache;
    create_ms[i] = m.create_ms;
    gpu[i] = m.is_gpu;
    requested_gpu[i] = m.requested_gpu;
    device_id[i] = m.device_id;
    threads[i] = m.num_threads;
    n_inputs[i] = (int)m.in_names_str.size();
    n_outputs[i] = (int)m.out_names_str.size();
    batch_dynamic[i] = m.batch_dynamic;
    spatial_dynamic[i] = m.spatial_dynamic;
    warmed_up[i] = m.warmed_up;
    fell_back[i] = m.fell_back_to_cpu;
    std::string ds;
    if (!m.in_dims.empty()) {
      for (size_t d = 0; d < m.in_dims[0].size(); ++d) {
        if (d) ds += "x";
        ds += (m.in_dims[0][d] > 0) ? std::to_string(m.in_dims[0][d]) : std::string("?");
      }
    }
    input_dims[i] = ds;
  }
  return Rcpp::DataFrame::create(
    Rcpp::Named("model") = model,
    Rcpp::Named("gpu") = gpu,
    Rcpp::Named("requested_gpu") = requested_gpu,
    Rcpp::Named("device_id") = device_id,
    Rcpp::Named("threads") = threads,
    Rcpp::Named("n_inputs") = n_inputs,
    Rcpp::Named("n_outputs") = n_outputs,
    Rcpp::Named("input_dims") = input_dims,
    Rcpp::Named("batch_dynamic") = batch_dynamic,
    Rcpp::Named("spatial_dynamic") = spatial_dynamic,
    Rcpp::Named("warmed_up") = warmed_up,
    Rcpp::Named("fell_back_to_cpu") = fell_back,
    Rcpp::Named("provider") = provider,
    Rcpp::Named("graph_cache") = graph_cache,
    Rcpp::Named("create_ms") = create_ms,
    Rcpp::Named("fallback_reason") = fallback_reason,
    Rcpp::Named("vram_pressured") = vram_pressured,
    Rcpp::Named("lru_rank") = lru_rank,
    Rcpp::Named("key") = key,
    Rcpp::Named("stringsAsFactors") = false
  );
}

// Execution providers compiled into the ONNX Runtime library at `lib_path`.
// [[Rcpp::export]]
Rcpp::CharacterVector onnx_available_providers_cpp(std::string lib_path) {
  const OrtApi* ort = get_ort_api(lib_path);
  std::vector<std::string> av = ort_available_providers(ort);
  return Rcpp::wrap(av);
}

// OrtApi version negotiated with the loaded runtime (0 when none is loaded).
// [[Rcpp::export]]
int onnx_api_version_cpp() {
  return (int)g_ort_api_version;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix run_onnx_inference_cpp(Rcpp::NumericVector tensor_vec,
                                           Rcpp::IntegerVector tensor_dims,
                                           std::string model_path,
                                           std::string lib_path,
                                           int num_threads = 0,
                                           bool use_gpu = false,
                                           int device_id = -1) {
  const OrtApi* ort = get_ort_api(lib_path);

  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  // Input/output names come from the cached session metadata. Querying them from the
  // session on every call allocated and freed two strings through the ORT allocator per
  // inference, which is pure overhead in batch and per-frame use.
  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names_v, out_names_v;
  get_session_io_names(ort, session, in_names_str, in_names_v, out_names_str, out_names_v);
  if (in_names_v.empty() || out_names_v.empty()) {
    Rcpp::stop("ONNX model exposes no inputs or outputs: " + model_path);
  }
  const char* input_name = in_names_v[0];
  const char* output_name = out_names_v[0];

  int64_t input_shape[4] = {
    (int64_t)tensor_dims[0],
    (int64_t)tensor_dims[1],
    (int64_t)tensor_dims[2],
    (int64_t)tensor_dims[3]
  };
  size_t total_elements = tensor_dims[0] * tensor_dims[1] * tensor_dims[2] * tensor_dims[3];

  std::vector<float> input_tensor_values;
  sexp_to_float(tensor_vec, input_tensor_values, total_elements);

  ONNXTensorElementDataType in_elem_type = session_input_type(ort, session, 0);

  OrtValue* input_tensor = NULL;
  std::vector<uint16_t> in_fp16;
  if (in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    float_vec_to_half(input_tensor_values, in_fp16);
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info,
      in_fp16.data(),
      total_elements * sizeof(uint16_t),
      input_shape,
      4,
      ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16,
      &input_tensor
    );
  } else {
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info,
      input_tensor_values.data(),
      total_elements * sizeof(float),
      input_shape,
      4,
      ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
      &input_tensor
    );
  }

  const char* input_names[] = { input_name };
  const char* output_names[] = { output_name };
  OrtValue* output_tensor = NULL;

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtStatus* status = ort->Run(
    session,
    run_options,
    input_names,
    (const OrtValue* const*)&input_tensor,
    1,
    output_names,
    1,
    &output_tensor
  );
  ort->ReleaseRunOptions(run_options);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseValue(input_tensor);
    Rcpp::stop("ONNX Run failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(output_tensor, &shape_info);
  size_t num_dims = 0;
  (void)ort->GetDimensionsCount(shape_info, &num_dims);
  std::vector<int64_t> out_dims(num_dims);
  (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);

  int out_h = 320;
  int out_w = 320;
  if (num_dims == 4) {
    out_h = (int)out_dims[2];
    out_w = (int)out_dims[3];
  } else if (num_dims == 3) {
    out_h = (int)out_dims[1];
    out_w = (int)out_dims[2];
  } else if (num_dims == 2) {
    out_h = (int)out_dims[0];
    out_w = (int)out_dims[1];
  }

  ONNXTensorElementDataType elem_type = ONNX_TENSOR_ELEMENT_DATA_TYPE_UNDEFINED;
  (void)ort->GetTensorElementType(shape_info, &elem_type);

  Rcpp::NumericMatrix out_mat(out_w, out_h);
  if (elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    const uint16_t* half_data = NULL;
    (void)ort->GetTensorMutableData(output_tensor, (void**)&half_data);
    for (int r = 0; r < out_h; ++r) {
      for (int c = 0; c < out_w; ++c) {
        out_mat(c, r) = half_to_double(half_data[r * out_w + c]);
      }
    }
  } else {
    const float* float_data = NULL;
    (void)ort->GetTensorMutableData(output_tensor, (void**)&float_data);
    for (int r = 0; r < out_h; ++r) {
      for (int c = 0; c < out_w; ++c) {
        out_mat(c, r) = (double)float_data[r * out_w + c];
      }
    }
  }

  ort->ReleaseTensorTypeAndShapeInfo(shape_info);
  ort->ReleaseValue(input_tensor);
  ort->ReleaseValue(output_tensor);

  return out_mat;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix run_sam2_inference_cpp(Rcpp::NumericVector tensor_vec,
                                           Rcpp::NumericVector points_x,
                                           Rcpp::NumericVector points_y,
                                           Rcpp::IntegerVector point_labels,
                                           std::string encoder_path,
                                           std::string decoder_path,
                                           std::string lib_path,
                                           int num_threads = 0,
                                           bool use_gpu = false,
                                           int device_id = -1,
                                           int mask_select = 0) {
  const OrtApi* ort = get_ort_api(lib_path);

  CachedSession cs_enc = get_or_create_cached_session(ort, encoder_path, num_threads, use_gpu, device_id);
  CachedSession cs_dec = get_or_create_cached_session(ort, decoder_path, num_threads, use_gpu, device_id);
  OrtSession* session_enc = cs_enc.session;
  OrtSession* session_dec = cs_dec.session;
  OrtMemoryInfo* memory_info = cs_enc.mem_info;

  // 3. Prepare Image Tensor [1, 3, 1024, 1024]
  size_t total_img_floats = 1 * 3 * 1024 * 1024;
  std::vector<float> img_values;
  sexp_to_float(tensor_vec, img_values, total_img_floats);

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  // 4. Encode (shared cache: a repeated prompt on the same image skips the backbone)
  OrtValue* enc_outputs[3] = { NULL, NULL, NULL };
  OrtValue* input_img_tensor = NULL;
  std::string enc_err;
  if (!sam2_encode_cached(ort, session_enc, memory_info, run_options, encoder_path,
                          img_values, enc_outputs, &input_img_tensor, &enc_err)) {
    ort->ReleaseRunOptions(run_options);
    if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
    Rcpp::stop("SAM 2.1 Encoder Run failed: " + enc_err);
  }

  // 5. Prepare Decoder Constant Inputs
  int mask_h = 256;
  int mask_w = 256;

  int64_t mask_input_shape[4] = { 1, 1, 256, 256 };
  std::vector<float> mask_input_vals(256 * 256, 0.0f);
  OrtValue* mask_input_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info,
    mask_input_vals.data(),
    mask_input_vals.size() * sizeof(float),
    mask_input_shape,
    4,
    ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
    &mask_input_tensor
  );

  int64_t has_mask_shape[1] = { 1 };
  float has_mask_val = 0.0f;
  OrtValue* has_mask_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info,
    &has_mask_val,
    sizeof(float),
    has_mask_shape,
    1,
    ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
    &has_mask_tensor
  );

  const char* dec_in_names[] = {
    "image_embed",
    "high_res_feats_0",
    "high_res_feats_1",
    "point_coords",
    "point_labels",
    "mask_input",
    "has_mask_input"
  };

  const char* dec_out_names[] = { "masks", "iou_predictions" };

  // out_mat has dimensions [width, height] = [256, 256] matching pliman
  Rcpp::NumericMatrix out_mat(mask_w, mask_h);
  for (int i = 0; i < mask_w; ++i) {
    for (int j = 0; j < mask_h; ++j) {
      out_mat(i, j) = 0.0;
    }
  }

  const int n_in_pts = (int)points_x.size();

  // A box prompt is a *single* prompt made of two labelled corner points (labels 2 and
  // 3). Feeding the corners through the per-point loop below sent them as two separate
  // one-point prompts, which SAM interprets as two unrelated clicks with invalid
  // labels; the resulting mask bore no relation to the requested box. Detect that case
  // and issue one prompt of shape [1, 2, 2]. Label-1 point sets keep the per-point
  // loop, whose max-over-masks behaviour is what gives "segment each clicked object".
  bool box_prompt = false;
  if (n_in_pts == 2 && (int)point_labels.size() == 2) {
    const int l0 = point_labels[0], l1 = point_labels[1];
    box_prompt = (l0 == 2 && l1 == 3) || (l0 == 3 && l1 == 2);
  }

  const int num_prompts = box_prompt ? 1 : std::max(1, n_in_pts);
  const int pts_per_prompt = box_prompt ? 2 : 1;

  for (int p = 0; p < num_prompts; ++p) {
    float cur_pt_coords[4];
    float cur_pt_lbl[2];
    if (box_prompt) {
      cur_pt_coords[0] = (float)points_x[0];
      cur_pt_coords[1] = (float)points_y[0];
      cur_pt_coords[2] = (float)points_x[1];
      cur_pt_coords[3] = (float)points_y[1];
      cur_pt_lbl[0] = (float)point_labels[0];
      cur_pt_lbl[1] = (float)point_labels[1];
    } else {
      cur_pt_coords[0] = (float)(p < n_in_pts ? points_x[p] : 512.0);
      cur_pt_coords[1] = (float)(p < n_in_pts ? points_y[p] : 512.0);
      cur_pt_lbl[0] = (float)(p < (int)point_labels.size() ? point_labels[p] : 1);
    }

    int64_t single_pt_shape[3] = { 1, (int64_t)pts_per_prompt, 2 };
    int64_t single_lbl_shape[2] = { 1, (int64_t)pts_per_prompt };

    OrtValue* single_pts_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info,
      cur_pt_coords,
      (size_t)pts_per_prompt * 2 * sizeof(float),
      single_pt_shape,
      3,
      ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
      &single_pts_tensor
    );

    OrtValue* single_lbl_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info,
      cur_pt_lbl,
      (size_t)pts_per_prompt * sizeof(float),
      single_lbl_shape,
      2,
      ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT,
      &single_lbl_tensor
    );

    const OrtValue* cur_dec_in_values[] = {
      enc_outputs[2], // image_embed
      enc_outputs[0], // high_res_feats_0
      enc_outputs[1], // high_res_feats_1
      single_pts_tensor,
      single_lbl_tensor,
      mask_input_tensor,
      has_mask_tensor
    };

    OrtValue* cur_dec_outputs[2] = { NULL, NULL };

    OrtStatus* dec_status = ort->Run(
      session_dec,
      run_options,
      dec_in_names,
      cur_dec_in_values,
      7,
      dec_out_names,
      2,
      cur_dec_outputs
    );

    if (dec_status == NULL) {
      OrtTensorTypeAndShapeInfo* iou_shape_info = NULL;
      (void)ort->GetTensorTypeAndShape(cur_dec_outputs[1], &iou_shape_info);
      size_t iou_dims_count = 0;
      (void)ort->GetDimensionsCount(iou_shape_info, &iou_dims_count);
      std::vector<int64_t> iou_dims(iou_dims_count);
      (void)ort->GetDimensions(iou_shape_info, iou_dims.data(), iou_dims_count);
      int num_masks = (iou_dims_count >= 2) ? (int)iou_dims[1] : 1;

      float* iou_data = NULL;
      (void)ort->GetTensorMutableData(cur_dec_outputs[1], (void**)&iou_data);

      float* mask_data = NULL;
      (void)ort->GetTensorMutableData(cur_dec_outputs[0], (void**)&mask_data);

      // Select best mask that is not the macro background
      int best_idx = 0;
      float best_score = -1e9f;
      for (int m = 0; m < num_masks; ++m) {
        size_t offset = (size_t)m * mask_h * mask_w;
        int fg_count = 0;
        for (int j = 0; j < mask_h * mask_w; ++j) {
          if (mask_data[offset + j] > 0.0f) fg_count++;
        }
        float fg_ratio = (float)fg_count / (float)(mask_h * mask_w);
        float score = iou_data[m];
        // If mask covers > 80% of canvas, it's the whole scene/background ambiguity mask
        if (fg_ratio > 0.80f) score -= 3.0f;
        if (score > best_score) {
          best_score = score;
          best_idx = m;
        }
      }
      // mask_select = 1 (SAM 3 exemplars from clicks): the largest of the good masks, i.e. the
      // whole object rather than the part under the click (a shirt instead of the person).
      if (mask_select == 1 && num_masks > 1) {
        float max_iou = -1e9f;
        for (int m = 0; m < num_masks; ++m) max_iou = std::max(max_iou, iou_data[m]);
        int best_area = -1;
        for (int m = 0; m < num_masks; ++m) {
          size_t offset = (size_t)m * mask_h * mask_w;
          int fg_count = 0;
          for (int j = 0; j < mask_h * mask_w; ++j) if (mask_data[offset + j] > 0.0f) fg_count++;
          const float fg_ratio = (float)fg_count / (float)(mask_h * mask_w);
          if (fg_ratio > 0.80f || iou_data[m] < max_iou - 0.15f) continue;
          if (fg_count > best_area) { best_area = fg_count; best_idx = m; }
        }
      }

      size_t slice_offset = (size_t)best_idx * mask_h * mask_w;
      for (int r = 0; r < mask_h; ++r) {
        for (int c = 0; c < mask_w; ++c) {
          float logit = mask_data[slice_offset + r * mask_w + c];
          double prob = 1.0 / (1.0 + std::exp(-(double)logit));
          // Store in out_mat(c, r) which is (X, Y)
          if (prob > out_mat(c, r)) {
            out_mat(c, r) = prob;
          }
        }
      }

      ort->ReleaseTensorTypeAndShapeInfo(iou_shape_info);
      ort->ReleaseValue(cur_dec_outputs[0]);
      ort->ReleaseValue(cur_dec_outputs[1]);
    } else {
      ort->ReleaseStatus(dec_status);
    }

    ort->ReleaseValue(single_pts_tensor);
    ort->ReleaseValue(single_lbl_tensor);
  }

  ort->ReleaseRunOptions(run_options);
  if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
  ort->ReleaseValue(mask_input_tensor);
  ort->ReleaseValue(has_mask_tensor);
  for (int i = 0; i < 3; ++i) ort->ReleaseValue(enc_outputs[i]);

  return out_mat;
}

struct DinoBox {
  double x1, y1, x2, y2;
  double score;
  int token_idx;
  int q = -1;  // query index, used to return the box's logits for every prompt token
};

// [[Rcpp::export]]
Rcpp::List run_grounding_dino_cpp(Rcpp::NumericVector pixel_values,
                                 Rcpp::IntegerVector input_ids,
                                 Rcpp::IntegerVector token_type_ids,
                                 Rcpp::IntegerVector attention_mask,
                                 std::string model_path,
                                 std::string lib_path,
                                 double box_threshold = 0.25,
                                 double text_threshold = 0.25,
                                 double iou_threshold = 0.5,
                                 int num_threads = 0,
                                 bool use_gpu = false,
                                 int device_id = -1) {
  const OrtApi* ort = get_ort_api(lib_path);

  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  // 1. Prepare pixel_values [1, 3, 800, 800]
  int64_t img_shape[4] = { 1, 3, 800, 800 };
  size_t total_pix = 1 * 3 * 800 * 800;
  std::vector<float> img_values;
  sexp_to_float(pixel_values, img_values, total_pix);
  OrtValue* pixel_tensor = NULL;
  // FP16 exports converted without keep_io_types take half-precision pixels.
  std::vector<uint16_t> img_values_fp16;
  if (session_input_type(ort, session, 0) == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    float_vec_to_half(img_values, img_values_fp16);
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, img_values_fp16.data(), total_pix * sizeof(uint16_t),
      img_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &pixel_tensor
    );
  } else {
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, img_values.data(), total_pix * sizeof(float),
      img_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &pixel_tensor
    );
  }

  // 2. Prepare input_ids [1, seq_len]
  int seq_len = input_ids.size();
  int64_t seq_shape[2] = { 1, (int64_t)seq_len };
  std::vector<int64_t> ids_vec(seq_len);
  for (int i = 0; i < seq_len; ++i) ids_vec[i] = (int64_t)input_ids[i];
  OrtValue* ids_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, ids_vec.data(), seq_len * sizeof(int64_t),
    seq_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &ids_tensor
  );

  // 3. Prepare token_type_ids [1, seq_len]
  std::vector<int64_t> type_vec(seq_len);
  for (int i = 0; i < seq_len; ++i) type_vec[i] = (int64_t)token_type_ids[i];
  OrtValue* type_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, type_vec.data(), seq_len * sizeof(int64_t),
    seq_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &type_tensor
  );

  // 4. Prepare attention_mask [1, seq_len]
  std::vector<int64_t> att_vec(seq_len);
  for (int i = 0; i < seq_len; ++i) att_vec[i] = (int64_t)attention_mask[i];
  OrtValue* att_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, att_vec.data(), seq_len * sizeof(int64_t),
    seq_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &att_tensor
  );

  // 5. Prepare pixel_mask [1, 800, 800]. The contents are constant (all ones), so the
  // 5 MB int64 buffer is allocated and filled once per process rather than per call.
  int64_t mask_shape[3] = { 1, 800, 800 };
  size_t total_mask_pix = 800 * 800;
  static std::vector<int64_t> mask_vec;
  if (mask_vec.size() != total_mask_pix) mask_vec.assign(total_mask_pix, 1LL);
  OrtValue* mask_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, mask_vec.data(), total_mask_pix * sizeof(int64_t),
    mask_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &mask_tensor
  );

  const char* in_names[] = {
    "pixel_values", "input_ids", "token_type_ids", "attention_mask", "pixel_mask"
  };
  const OrtValue* in_tensors[] = {
    pixel_tensor, ids_tensor, type_tensor, att_tensor, mask_tensor
  };

  const char* out_names[] = { "logits", "pred_boxes" };
  OrtValue* out_tensors[2] = { NULL, NULL };

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtStatus* status = ort->Run(
    session, run_options, in_names, in_tensors, 5, out_names, 2, out_tensors
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(pixel_tensor);
    ort->ReleaseValue(ids_tensor);
    ort->ReleaseValue(type_tensor);
    ort->ReleaseValue(att_tensor);
    ort->ReleaseValue(mask_tensor);
    Rcpp::stop("Grounding DINO inference failed: " + msg);
  }

  // Outputs may be half precision (FP16 export without keep_io_types): widen them.
  std::vector<float> logits_conv, boxes_conv;
  float* logits_data = NULL;
  float* boxes_data = NULL;
  for (int oi = 0; oi < 2; ++oi) {
    ONNXTensorElementDataType et = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
    size_t cnt = 0;
    OrtTensorTypeAndShapeInfo* oinfo = NULL;
    if (ort->GetTensorTypeAndShape(out_tensors[oi], &oinfo) == NULL && oinfo != NULL) {
      (void)ort->GetTensorElementType(oinfo, &et);
      (void)ort->GetTensorShapeElementCount(oinfo, &cnt);
      ort->ReleaseTensorTypeAndShapeInfo(oinfo);
    }
    void* raw = NULL;
    (void)ort->GetTensorMutableData(out_tensors[oi], &raw);
    std::vector<float>& conv = (oi == 0) ? logits_conv : boxes_conv;
    float* ptr = (float*)raw;
    if (et == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16 && raw != NULL) {
      conv.resize(cnt);
      const uint16_t* h = (const uint16_t*)raw;
      for (size_t k = 0; k < cnt; ++k) conv[k] = half_to_float(h[k]);
      ptr = conv.data();
    }
    if (oi == 0) logits_data = ptr; else boxes_data = ptr;
  }

  // Read the query and token counts from the logits tensor instead of assuming the
  // 900 x 256 shape of one particular export: a model exported with different values
  // previously caused out-of-bounds reads.
  int num_queries = 900;
  int num_tokens = 256;
  {
    OrtTensorTypeAndShapeInfo* lg_info = NULL;
    if (ort->GetTensorTypeAndShape(out_tensors[0], &lg_info) == NULL && lg_info != NULL) {
      size_t nd = 0;
      (void)ort->GetDimensionsCount(lg_info, &nd);
      std::vector<int64_t> lg_dims(nd);
      if (nd > 0) (void)ort->GetDimensions(lg_info, lg_dims.data(), nd);
      if (nd >= 3) {
        if (lg_dims[1] > 0) num_queries = (int)lg_dims[1];
        if (lg_dims[2] > 0) num_tokens = (int)lg_dims[2];
      } else if (nd == 2) {
        if (lg_dims[0] > 0) num_queries = (int)lg_dims[0];
        if (lg_dims[1] > 0) num_tokens = (int)lg_dims[1];
      }
      ort->ReleaseTensorTypeAndShapeInfo(lg_info);
    }
  }

  // Tokens [1, seq_len - 2] carry the prompt; index 0 is [CLS] and seq_len-1 is [SEP].
  const int t_end = std::min(seq_len - 1, num_tokens);

  // Compare logits rather than probabilities to find the winning token, and convert
  // only once per query: sigmoid is monotonic, so the argmax is identical, and the
  // thresholds are mapped into logit space so that the exp() is skipped entirely for
  // queries that cannot pass. Thresholds <= 0 or >= 1 are handled without logit().
  const double eff_text_thr = (text_threshold > 0.0) ? text_threshold : 0.0;
  const double gate_prob = std::max(box_threshold, eff_text_thr);
  const bool gate_always = (gate_prob <= 0.0);
  const float gate_logit = gate_always ? -std::numeric_limits<float>::infinity()
                         : (gate_prob >= 1.0 ? std::numeric_limits<float>::infinity()
                            : (float)std::log(gate_prob / (1.0 - gate_prob)));

  std::vector<DinoBox> candidates;
  for (int q = 0; q < num_queries; ++q) {
    const float* row = logits_data + (size_t)q * num_tokens;

    float max_logit = -std::numeric_limits<float>::infinity();
    int best_t = -1;
    for (int t = 1; t < t_end; ++t) {
      if (row[t] > max_logit) {
        max_logit = row[t];
        best_t = t;
      }
    }
    if (best_t < 0) continue;

    // A box survives only if its strongest prompt token clears both box_threshold and
    // text_threshold. The latter was previously accepted and never used, so
    // text_threshold had no effect on the result at all.
    if (!(max_logit >= gate_logit)) continue;

    const double max_prob = 1.0 / (1.0 + std::exp(-(double)max_logit));

    float cx = boxes_data[(size_t)q * 4 + 0];
    float cy = boxes_data[(size_t)q * 4 + 1];
    float w  = boxes_data[(size_t)q * 4 + 2];
    float h  = boxes_data[(size_t)q * 4 + 3];

    DinoBox b;
    b.x1 = std::max(0.0, (double)(cx - w / 2.0));
    b.y1 = std::max(0.0, (double)(cy - h / 2.0));
    b.x2 = std::min(1.0, (double)(cx + w / 2.0));
    b.y2 = std::min(1.0, (double)(cy + h / 2.0));
    b.score = max_prob;
    b.token_idx = best_t;
    b.q = q;
    candidates.push_back(b);
  }

  std::sort(candidates.begin(), candidates.end(), [](const DinoBox& a, const DinoBox& b) {
    return a.score > b.score;
  });

  // Apply NMS
  std::vector<DinoBox> kept;
  std::vector<bool> suppressed(candidates.size(), false);
  for (size_t i = 0; i < candidates.size(); ++i) {
    if (suppressed[i]) continue;
    kept.push_back(candidates[i]);
    for (size_t j = i + 1; j < candidates.size(); ++j) {
      if (suppressed[j]) continue;
      double ix1 = std::max(candidates[i].x1, candidates[j].x1);
      double iy1 = std::max(candidates[i].y1, candidates[j].y1);
      double ix2 = std::min(candidates[i].x2, candidates[j].x2);
      double iy2 = std::min(candidates[i].y2, candidates[j].y2);
      double iw = std::max(0.0, ix2 - ix1);
      double ih = std::max(0.0, iy2 - iy1);
      double inter = iw * ih;
      double area1 = (candidates[i].x2 - candidates[i].x1) * (candidates[i].y2 - candidates[i].y1);
      double area2 = (candidates[j].x2 - candidates[j].x1) * (candidates[j].y2 - candidates[j].y1);
      double union_a = area1 + area2 - inter;
      double iou = (union_a > 0.0) ? (inter / union_a) : 0.0;
      if (iou > iou_threshold) {
        suppressed[j] = true;
      }
    }
  }

  int num_kept = (int)kept.size();
  Rcpp::NumericMatrix res_boxes(num_kept, 4);
  Rcpp::NumericVector res_scores(num_kept);
  Rcpp::IntegerVector res_tokens(num_kept);

  // Logits of every token for each kept box (rows = boxes, columns = tokens 0..t_end-1,
  // 0-based like token_indices). With several concepts in one prompt, R compares whole
  // phrases with them instead of relying on the single strongest token, which is often a
  // word shared by all concepts (e.g. "tomato" in "red tomato, green tomato").
  // Filled here because logits_data belongs to an output tensor released below.
  const int n_tok_cols = std::max(0, t_end);
  Rcpp::NumericMatrix res_token_logits(num_kept, n_tok_cols);

  for (int i = 0; i < num_kept; ++i) {
    res_boxes(i, 0) = kept[i].x1;
    res_boxes(i, 1) = kept[i].y1;
    res_boxes(i, 2) = kept[i].x2;
    res_boxes(i, 3) = kept[i].y2;
    res_scores[i]   = kept[i].score;
    res_tokens[i]   = kept[i].token_idx;
    if (kept[i].q >= 0) {
      const float* row = logits_data + (size_t)kept[i].q * num_tokens;
      for (int t = 0; t < n_tok_cols; ++t) res_token_logits(i, t) = row[t];
    }
  }

  // Cleanup
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(pixel_tensor);
  ort->ReleaseValue(ids_tensor);
  ort->ReleaseValue(type_tensor);
  ort->ReleaseValue(att_tensor);
  ort->ReleaseValue(mask_tensor);
  ort->ReleaseValue(out_tensors[0]);
  ort->ReleaseValue(out_tensors[1]);

  return Rcpp::List::create(
    Rcpp::Named("boxes") = res_boxes,
    Rcpp::Named("scores") = res_scores,
    Rcpp::Named("token_indices") = res_tokens,
    Rcpp::Named("token_logits") = res_token_logits
  );
}

// [[Rcpp::export]]
Rcpp::List run_sam2_instances_cpp(Rcpp::NumericVector tensor_vec,
                                  Rcpp::NumericMatrix boxes,
                                  double orig_w,
                                  double orig_h,
                                  std::string encoder_path,
                                  std::string decoder_path,
                                  std::string lib_path,
                                  int num_threads = 0,
                                  bool use_gpu = false,
                                  int device_id = -1,
                                  int batch_size = 64) {
  const OrtApi* ort = get_ort_api(lib_path);

  CachedSession cs_enc = get_or_create_cached_session(ort, encoder_path, num_threads, use_gpu, device_id);
  CachedSession cs_dec = get_or_create_cached_session(ort, decoder_path, num_threads, use_gpu, device_id);
  OrtSession* session_enc = cs_enc.session;
  OrtSession* session_dec = cs_dec.session;
  OrtMemoryInfo* memory_info = cs_enc.mem_info;

  // 1. Encode ONCE on [1, 3, 1024, 1024], through the shared feature cache. A second
  // Grounded-SAM pass over the same image -- another text prompt, or a re-run after a
  // threshold change in the review loop -- now skips the backbone entirely.
  size_t total_img_floats = 1 * 3 * 1024 * 1024;
  std::vector<float> img_values;
  sexp_to_float(tensor_vec, img_values, total_img_floats);

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* enc_outputs[3] = { NULL, NULL, NULL };
  OrtValue* input_img_tensor = NULL;
  std::string enc_err;
  if (!sam2_encode_cached(ort, session_enc, memory_info, run_options, encoder_path,
                          img_values, enc_outputs, &input_img_tensor, &enc_err)) {
    ort->ReleaseRunOptions(run_options);
    if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
    Rcpp::stop("SAM 2.1 Encoder Run failed: " + enc_err);
  }

  // 2. Decoder Common Setup
  int mask_h = 256;
  int mask_w = 256;
  int num_boxes = boxes.nrow();
  Rcpp::List res_masks(num_boxes);

  const char* dec_in_names[] = {
    "image_embed", "high_res_feats_0", "high_res_feats_1",
    "point_coords", "point_labels", "mask_input", "has_mask_input"
  };
  const char* dec_out_names[] = { "masks", "iou_predictions" };

  int b_size = std::max(1, batch_size);

  // GPU decoder: upload the image features once for all box batches (IoBinding).
  const bool inst_dec_on_gpu = (cs_dec.meta != NULL) && cs_dec.meta->is_gpu;
  std::unique_ptr<SamDecoderBinding> inst_binding;
  if (inst_dec_on_gpu && num_boxes > b_size) {
    inst_binding.reset(new SamDecoderBinding(ort, session_dec, enc_outputs, memory_info));
    if (!inst_binding->ok()) inst_binding.reset();
  }

  for (int start_idx = 0; start_idx < num_boxes; start_idx += b_size) {
    int cur_batch = std::min(b_size, num_boxes - start_idx);

    std::vector<float> box_coords((size_t)cur_batch * 4);
    std::vector<float> box_labels((size_t)cur_batch * 2);
    for (int k = 0; k < cur_batch; ++k) {
      int b = start_idx + k;
      float x1 = (float)(boxes(b, 0) / orig_w * 1024.0);
      float y1 = (float)(boxes(b, 1) / orig_h * 1024.0);
      float x2 = (float)(boxes(b, 2) / orig_w * 1024.0);
      float y2 = (float)(boxes(b, 3) / orig_h * 1024.0);

      box_coords[k * 4 + 0] = x1;
      box_coords[k * 4 + 1] = y1;
      box_coords[k * 4 + 2] = x2;
      box_coords[k * 4 + 3] = y2;

      box_labels[k * 2 + 0] = 2.0f;
      box_labels[k * 2 + 1] = 3.0f;
    }

    int64_t pts_shape[3] = { (int64_t)cur_batch, 2, 2 };
    int64_t lbls_shape[2] = { (int64_t)cur_batch, 2 };
    int64_t mask_input_shape[4] = { (int64_t)cur_batch, 1, 256, 256 };
    int64_t has_mask_shape[1] = { (int64_t)cur_batch };

    std::vector<float> mask_input_vals((size_t)cur_batch * 256 * 256, 0.0f);
    std::vector<float> has_mask_vals((size_t)cur_batch, 0.0f);

    OrtValue* pts_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, box_coords.data(), box_coords.size() * sizeof(float),
      pts_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &pts_tensor
    );

    OrtValue* lbl_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, box_labels.data(), box_labels.size() * sizeof(float),
      lbls_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &lbl_tensor
    );

    OrtValue* mask_input_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, mask_input_vals.data(), mask_input_vals.size() * sizeof(float),
      mask_input_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &mask_input_tensor
    );

    OrtValue* has_mask_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, has_mask_vals.data(), has_mask_vals.size() * sizeof(float),
      has_mask_shape, 1, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &has_mask_tensor
    );

    const OrtValue* cur_dec_in_values[] = {
      enc_outputs[2], enc_outputs[0], enc_outputs[1],
      pts_tensor, lbl_tensor, mask_input_tensor, has_mask_tensor
    };

    OrtValue* cur_dec_outputs[2] = { NULL, NULL };
    OrtStatus* dec_status = inst_binding
      ? inst_binding->run(run_options, pts_tensor, lbl_tensor, mask_input_tensor, has_mask_tensor, cur_dec_outputs)
      : ort->Run(session_dec, run_options, dec_in_names, cur_dec_in_values, 7, dec_out_names, 2, cur_dec_outputs);

    if (dec_status == NULL) {
      OrtTensorTypeAndShapeInfo* iou_shape_info = NULL;
      (void)ort->GetTensorTypeAndShape(cur_dec_outputs[1], &iou_shape_info);
      size_t iou_dims_count = 0;
      (void)ort->GetDimensionsCount(iou_shape_info, &iou_dims_count);
      std::vector<int64_t> iou_dims(iou_dims_count);
      (void)ort->GetDimensions(iou_shape_info, iou_dims.data(), iou_dims_count);
      int num_masks = (iou_dims_count >= 2) ? (int)iou_dims[1] : 3;

      float* iou_data = NULL;
      (void)ort->GetTensorMutableData(cur_dec_outputs[1], (void**)&iou_data);

      float* mask_data = NULL;
      (void)ort->GetTensorMutableData(cur_dec_outputs[0], (void**)&mask_data);

      for (int k = 0; k < cur_batch; ++k) {
        int best_idx = 0;
        float best_score = -1e9f;
        for (int m = 0; m < num_masks; ++m) {
          float score = iou_data[k * num_masks + m];
          if (score > best_score) {
            best_score = score;
            best_idx = m;
          }
        }

        Rcpp::NumericMatrix inst_mat(mask_w, mask_h);
        size_t slice_offset = ((size_t)k * num_masks + (size_t)best_idx) * mask_h * mask_w;
        for (int r = 0; r < mask_h; ++r) {
          for (int c = 0; c < mask_w; ++c) {
            float logit = mask_data[slice_offset + r * mask_w + c];
            double prob = 1.0 / (1.0 + std::exp(-(double)logit));
            inst_mat(c, r) = prob;
          }
        }
        res_masks[start_idx + k] = inst_mat;
      }

      ort->ReleaseTensorTypeAndShapeInfo(iou_shape_info);
      ort->ReleaseValue(cur_dec_outputs[0]);
      ort->ReleaseValue(cur_dec_outputs[1]);
    } else {
      ort->ReleaseStatus(dec_status);
      // Fallback: sequential single-box execution
      for (int k = 0; k < cur_batch; ++k) {
        int b = start_idx + k;
        float x1 = (float)(boxes(b, 0) / orig_w * 1024.0);
        float y1 = (float)(boxes(b, 1) / orig_h * 1024.0);
        float x2 = (float)(boxes(b, 2) / orig_w * 1024.0);
        float y2 = (float)(boxes(b, 3) / orig_h * 1024.0);

        float s_coords[4] = { x1, y1, x2, y2 };
        float s_labels[2] = { 2.0f, 3.0f };
        int64_t s_pts_shape[3] = { 1, 2, 2 };
        int64_t s_lbls_shape[2] = { 1, 2 };
        int64_t s_mask_shape[4] = { 1, 1, 256, 256 };
        int64_t s_has_mask_shape[1] = { 1 };
        std::vector<float> s_mask_vals(256 * 256, 0.0f);
        float s_has_val = 0.0f;

        OrtValue* s_pts_t = NULL;
        (void)ort->CreateTensorWithDataAsOrtValue(memory_info, s_coords, 4 * sizeof(float), s_pts_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &s_pts_t);
        OrtValue* s_lbl_t = NULL;
        (void)ort->CreateTensorWithDataAsOrtValue(memory_info, s_labels, 2 * sizeof(float), s_lbls_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &s_lbl_t);
        OrtValue* s_mask_t = NULL;
        (void)ort->CreateTensorWithDataAsOrtValue(memory_info, s_mask_vals.data(), s_mask_vals.size() * sizeof(float), s_mask_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &s_mask_t);
        OrtValue* s_has_t = NULL;
        (void)ort->CreateTensorWithDataAsOrtValue(memory_info, &s_has_val, sizeof(float), s_has_mask_shape, 1, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &s_has_t);

        const OrtValue* s_in_values[] = { enc_outputs[2], enc_outputs[0], enc_outputs[1], s_pts_t, s_lbl_t, s_mask_t, s_has_t };
        OrtValue* s_outputs[2] = { NULL, NULL };
        OrtStatus* s_status = ort->Run(session_dec, run_options, dec_in_names, s_in_values, 7, dec_out_names, 2, s_outputs);

        Rcpp::NumericMatrix inst_mat(mask_w, mask_h);
        if (s_status == NULL) {
          float* s_iou = NULL;
          (void)ort->GetTensorMutableData(s_outputs[1], (void**)&s_iou);
          float* s_mask = NULL;
          (void)ort->GetTensorMutableData(s_outputs[0], (void**)&s_mask);
          int best_m = 0;
          float best_s = -1e9f;
          for (int m = 0; m < 3; ++m) {
            if (s_iou[m] > best_s) { best_s = s_iou[m]; best_m = m; }
          }
          size_t s_off = (size_t)best_m * mask_h * mask_w;
          for (int r = 0; r < mask_h; ++r) {
            for (int c = 0; c < mask_w; ++c) {
              float logit = s_mask[s_off + r * mask_w + c];
              inst_mat(c, r) = 1.0 / (1.0 + std::exp(-(double)logit));
            }
          }
          ort->ReleaseValue(s_outputs[0]);
          ort->ReleaseValue(s_outputs[1]);
        } else {
          ort->ReleaseStatus(s_status);
        }
        ort->ReleaseValue(s_pts_t);
        ort->ReleaseValue(s_lbl_t);
        ort->ReleaseValue(s_mask_t);
        ort->ReleaseValue(s_has_t);
        res_masks[b] = inst_mat;
      }
    }

    ort->ReleaseValue(pts_tensor);
    ort->ReleaseValue(lbl_tensor);
    ort->ReleaseValue(mask_input_tensor);
    ort->ReleaseValue(has_mask_tensor);
  }

  // Cleanup
  ort->ReleaseRunOptions(run_options);
  if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
  for (int i = 0; i < 3; ++i) ort->ReleaseValue(enc_outputs[i]);

  return res_masks;
}

// [[Rcpp::export]]
Rcpp::List run_sam2_persam_cpp(Rcpp::NumericVector tensor_vec,
                               Rcpp::NumericVector exemplar_x,
                               Rcpp::NumericVector exemplar_y,
                               double orig_w,
                               double orig_h,
                               std::string encoder_path,
                               std::string decoder_path,
                               std::string lib_path,
                               double sim_threshold = 0.5,
                               double min_dist = 16.0,
                               double iou_threshold = 0.5,
                               int max_objects = 200,
                               int feat_res = 256,
                               int num_threads = 0,
                               bool use_gpu = false,
                               int device_id = -1,
                               Rcpp::Nullable<Rcpp::List> precomputed_prototypes = R_NilValue,
                               int max_prototypes = 48,
                               int max_active = 8,
                               bool use_negatives = false) {
  // The SAM 2.1 Hiera backbone has been reported to trigger DirectML driver faults
  // (DXGI_ERROR_DEVICE_HUNG 887A0006) in its hierarchical attention / mask-downscaling
  // kernels on some driver and runtime combinations, which takes down the whole R
  // session rather than raising a recoverable error. GPU execution is therefore
  // opt-in: `use_gpu` is honoured when the caller explicitly asks for it (R exposes
  // this as `sam_device = "gpu"`), while the default path stays on CPU and is
  // numerically unchanged. On hardware where DirectML is stable this is roughly an
  // order of magnitude faster, since the encoder dominates the cost.
  if (max_objects <= 0) max_objects = 100000;

  const OrtApi* ort = get_ort_api(lib_path);

  // Decoder threading depends on how stage 7 drives it, and the two devices want
  // opposite strategies (measured, see the comment there): on GPU one batched Run at a
  // time with the full thread budget; on CPU many single-prompt Runs fanned out across
  // an OpenMP loop, each with one intra-op thread so the two levels do not multiply.
  CachedSession cs_enc = get_or_create_cached_session(ort, encoder_path, num_threads, use_gpu, device_id);
  CachedSession cs_dec = get_or_create_cached_session(ort, decoder_path,
                                                     use_gpu ? num_threads : 1,
                                                     use_gpu, device_id);
  const bool dec_on_gpu = (cs_dec.meta != NULL) && cs_dec.meta->is_gpu;
  OrtSession* session_enc = cs_enc.session;
  OrtSession* session_dec = cs_dec.session;
  OrtMemoryInfo* memory_info = cs_enc.mem_info;

  // 1. Run the SAM 2.1 encoder once on [1, 3, 1024, 1024]; sam2_encode_cached() owns
  // the tensor shape and the feature cache.
  size_t total_img_floats = 1 * 3 * 1024 * 1024;
  std::vector<float> img_values;
  sexp_to_float(tensor_vec, img_values, total_img_floats);

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  // 1b. Encode through the shared feature cache. Re-running the same image with a
  // different sim_threshold, min_dist or feat_res therefore costs only the matching
  // and decoding stages, which is what makes interactive tuning usable.
  OrtValue* enc_outputs[3] = { NULL, NULL, NULL };
  OrtValue* input_img_tensor = NULL;
  std::string enc_err;
  uint64_t cur_img_key = 0;
  if (!sam2_encode_cached(ort, session_enc, memory_info, run_options, encoder_path,
                          img_values, enc_outputs, &input_img_tensor, &enc_err,
                          &cur_img_key)) {
    ort->ReleaseRunOptions(run_options);
    if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
    Rcpp::stop("SAM 2.1 Encoder Run failed: " + enc_err);
  }

  // 2. Decoder Common Setup
  int mask_h = 256;
  int mask_w = 256;

  int64_t mask_input_shape[4] = { 1, 1, 256, 256 };
  std::vector<float> mask_input_vals(256 * 256, 0.0f);
  OrtValue* mask_input_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, mask_input_vals.data(), mask_input_vals.size() * sizeof(float),
    mask_input_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &mask_input_tensor
  );

  int64_t has_mask_shape[1] = { 1 };
  float has_mask_val = 0.0f;
  OrtValue* has_mask_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, &has_mask_val, sizeof(float),
    has_mask_shape, 1, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &has_mask_tensor
  );

  const char* dec_in_names[] = {
    "image_embed", "high_res_feats_0", "high_res_feats_1",
    "point_coords", "point_labels", "mask_input", "has_mask_input"
  };
  const char* dec_out_names[] = { "masks", "iou_predictions" };

  float* embed_data = NULL;
  (void)ort->GetTensorMutableData(enc_outputs[2], (void**)&embed_data);

  float* hr0_data = NULL;
  (void)ort->GetTensorMutableData(enc_outputs[0], (void**)&hr0_data);

  // 3. Extract Multi-Prototype Feature Vectors (both 256-dim semantic and 32-dim high-res) and Dense Exemplar Kernels
  std::vector<std::vector<float>> exemplar_prototypes;
  std::vector<std::vector<float>> exemplar_prototypes_hr0;
  std::vector<float> exemplar_areas;
  std::vector<DenseExemplarKernel> exemplar_dense_kernels;
  float min_ex_area = 1e9f;
  float max_ex_area = 0.0f;
  float avg_ex_area = 100.0f;

  // Prototypes carried over from previous images are held separately and appended
  // *after* the prototypes extracted from the clicks on this image. The previous code
  // loaded them first and appended the new ones, so the later resize(8) discarded
  // exactly the freshly clicked exemplars: with 8 accumulated prototypes, new clicks
  // in the review loop had no effect on the similarity map.
  std::vector<std::vector<float>> carried_prototypes;
  std::vector<std::vector<float>> carried_prototypes_hr0;
  std::vector<DenseExemplarKernel> carried_dense_kernels;
  // Negative (background) prototypes carried over from previous images. They are
  // kept apart from the positive bank: they only lower the score of cells that look
  // more like a learned background than like the object (see step 4).
  std::vector<std::vector<float>> carried_negatives;

  if (precomputed_prototypes.isNotNull()) {
    Rcpp::List p_list(precomputed_prototypes.get());
    if (p_list.containsElementNamed("negative") && !Rf_isNull(p_list["negative"])) {
      Rcpp::List neg_list = p_list["negative"];
      int max_to_load = std::min((int)neg_list.size(), std::max(1, max_prototypes));
      for (int i = 0; i < max_to_load; ++i) {
        if (Rf_isNull(neg_list[i])) continue;
        Rcpp::NumericVector nv = neg_list[i];
        if (nv.size() != 256) continue;
        carried_negatives.push_back(std::vector<float>(nv.begin(), nv.end()));
      }
    }
    if (p_list.containsElementNamed("semantic")) {
      Rcpp::List sem_list = p_list["semantic"];
      int max_to_load = std::min((int)sem_list.size(), std::max(1, max_prototypes));
      for (int i = 0; i < max_to_load; ++i) {
        Rcpp::NumericVector sv = sem_list[i];
        std::vector<float> fv(sv.begin(), sv.end());
        carried_prototypes.push_back(fv);
      }
    }
    if (p_list.containsElementNamed("hr0")) {
      Rcpp::List hr_list = p_list["hr0"];
      int max_to_load = std::min((int)hr_list.size(), std::max(1, max_prototypes));
      for (int i = 0; i < max_to_load; ++i) {
        Rcpp::NumericVector hv = hr_list[i];
        std::vector<float> fv(hv.begin(), hv.end());
        carried_prototypes_hr0.push_back(fv);
      }
    }
    // Dense ZNCC kernels serialized by a previous call, so that feat_res = 1024 works
    // on images 2..N of a batch instead of producing an all-zero similarity map.
    if (p_list.containsElementNamed("dense")) {
      Rcpp::List d_list = p_list["dense"];
      int max_to_load = std::min((int)d_list.size(), std::max(1, max_prototypes));
      for (int i = 0; i < max_to_load; ++i) {
        if (Rf_isNull(d_list[i])) continue;
        Rcpp::List dk = d_list[i];
        if (!dk.containsElementNamed("dx") || !dk.containsElementNamed("t_zero")) continue;
        Rcpp::IntegerVector dxv = dk["dx"];
        Rcpp::IntegerVector dyv = dk["dy"];
        Rcpp::NumericVector wv  = dk["w"];
        Rcpp::NumericMatrix tz  = dk["t_zero"];
        int n_ent = (int)dxv.size();
        if (n_ent < 1 || (int)dyv.size() != n_ent || (int)wv.size() != n_ent ||
            tz.nrow() != n_ent || tz.ncol() != 3) continue;
        DenseExemplarKernel dkern;
        dkern.radius = dk.containsElementNamed("radius") ? Rcpp::as<int>(dk["radius"]) : 16;
        dkern.sum_w = dk.containsElementNamed("sum_w") ? Rcpp::as<float>(dk["sum_w"]) : 1.0f;
        if (dkern.sum_w < 1e-5f) dkern.sum_w = 1.0f;
        dkern.inv_sum_w = 1.0f / dkern.sum_w;
        dkern.tmpl_std = dk.containsElementNamed("tmpl_std") ? Rcpp::as<float>(dk["tmpl_std"]) : 1.0f;
        if (dkern.tmpl_std < 1e-6f) dkern.tmpl_std = 1.0f;
        dkern.entries.reserve(n_ent);
        for (int k = 0; k < n_ent; ++k) {
          ZnccKernelEntry ke;
          ke.dx = dxv[k];
          ke.dy = dyv[k];
          ke.w = (float)wv[k];
          ke.t_zero[0] = (float)tz(k, 0);
          ke.t_zero[1] = (float)tz(k, 1);
          ke.t_zero[2] = (float)tz(k, 2);
          dkern.entries.push_back(ke);
        }
        build_zncc_spans(dkern);
        carried_dense_kernels.push_back(dkern);
      }
    }
    if (p_list.containsElementNamed("avg_area")) {
      avg_ex_area = Rcpp::as<float>(p_list["avg_area"]);
    }
    if (p_list.containsElementNamed("min_area")) {
      min_ex_area = Rcpp::as<float>(p_list["min_area"]);
    }
    if (p_list.containsElementNamed("max_area")) {
      max_ex_area = Rcpp::as<float>(p_list["max_area"]);
    }
  }

  int num_exemplars = (int)exemplar_x.size();
  if (precomputed_prototypes.isNull() && num_exemplars < 1) {
    exemplar_x = Rcpp::NumericVector::create(orig_w / 2.0);
    exemplar_y = Rcpp::NumericVector::create(orig_h / 2.0);
    num_exemplars = 1;
  }

  // Coverage of each 64x64 embedding cell by each exemplar's mask (0..1), kept to build
  // the negative prototypes once every exemplar of this image is known. Empty when
  // the decoder failed for that exemplar.
  std::vector<std::vector<float>> exemplar_cov;

  if (num_exemplars > 0) {
    exemplar_cov.assign((size_t)num_exemplars, std::vector<float>());
    for (int ex = 0; ex < num_exemplars; ++ex) {
    float px = (float)(exemplar_x[ex] / orig_w * 1024.0);
    float py = (float)(exemplar_y[ex] / orig_h * 1024.0);
    px = std::max(0.0f, std::min(1023.0f, px));
    py = std::max(0.0f, std::min(1023.0f, py));

    float pt_coords[2] = { px, py };
    float pt_label[1] = { 1.0f };

    int64_t pt_shape[3] = { 1, 1, 2 };
    int64_t lbl_shape[2] = { 1, 1 };

    OrtValue* ex_pts_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, pt_coords, 2 * sizeof(float),
      pt_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &ex_pts_tensor
    );

    OrtValue* ex_lbl_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, pt_label, 1 * sizeof(float),
      lbl_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &ex_lbl_tensor
    );

    const OrtValue* ex_dec_in_values[] = {
      enc_outputs[2], enc_outputs[0], enc_outputs[1],
      ex_pts_tensor, ex_lbl_tensor, mask_input_tensor, has_mask_tensor
    };

    OrtValue* ex_dec_outputs[2] = { NULL, NULL };
    OrtStatus* ex_dec_status = ort->Run(
      session_dec, run_options, dec_in_names, ex_dec_in_values, 7, dec_out_names, 2, ex_dec_outputs
    );

    std::vector<float> proto_v(256, 0.0f);
    std::vector<float> proto_hr0(32, 0.0f);

    if (ex_dec_status == NULL) {
      OrtTensorTypeAndShapeInfo* iou_shape_info = NULL;
      (void)ort->GetTensorTypeAndShape(ex_dec_outputs[1], &iou_shape_info);
      size_t iou_dims_count = 0;
      (void)ort->GetDimensionsCount(iou_shape_info, &iou_dims_count);
      std::vector<int64_t> iou_dims(iou_dims_count);
      (void)ort->GetDimensions(iou_shape_info, iou_dims.data(), iou_dims_count);
      int num_masks = (iou_dims_count >= 2) ? (int)iou_dims[1] : 1;

      float* iou_data = NULL;
      (void)ort->GetTensorMutableData(ex_dec_outputs[1], (void**)&iou_data);

      float* mask_data = NULL;
      (void)ort->GetTensorMutableData(ex_dec_outputs[0], (void**)&mask_data);

      int best_idx = 0;
      float best_score = -1e9f;
      for (int m = 0; m < num_masks; ++m) {
        if (iou_data[m] > best_score) {
          best_score = iou_data[m];
          best_idx = m;
        }
      }

      size_t slice_offset = (size_t)best_idx * mask_h * mask_w;
      float total_weight = 0.0f;
      float total_hr0_weight = 0.0f;

      // Extract 32-D high-resolution prototype directly on 256x256 mask
      for (int r = 0; r < 256; ++r) {
        for (int k = 0; k < 256; ++k) {
          if (mask_data[slice_offset + (size_t)r * 256 + k] > 0.0f) {
            total_hr0_weight += 1.0f;
            size_t cell_offset = (size_t)r * 256 + k;
            for (int c = 0; c < 32; ++c) {
              proto_hr0[c] += hr0_data[(size_t)c * 65536 + cell_offset];
            }
          }
        }
      }
      if (total_hr0_weight > 0.0f) {
        for (int c = 0; c < 32; ++c) proto_hr0[c] /= total_hr0_weight;
        exemplar_areas.push_back(total_hr0_weight);
      } else {
        int k256 = std::min(255, std::max(0, (int)(px / 4.0f)));
        int r256 = std::min(255, std::max(0, (int)(py / 4.0f)));
        size_t cell_offset = (size_t)r256 * 256 + k256;
        for (int c = 0; c < 32; ++c) proto_hr0[c] = hr0_data[(size_t)c * 65536 + cell_offset];
        exemplar_areas.push_back(50.0f);
      }

      // Extract 256-D semantic prototype from 64x64 embed.
      // Each embedding cell sees a 16x16 px patch (and a wider receptive field), so the
      // cells on the rim of the mask mix object and background. Averaging them in made
      // the prototype partly describe the background it was clicked on, which then fired
      // on that background in later images. The prototype is therefore taken from the
      // interior of the mask (cells fully covered whose 8 neighbours are at least half
      // covered, i.e. the mask eroded by one cell). Small objects with no interior cell
      // fall back to the half-covered cells and then to the previous rule (> 10%).
      std::vector<float> cov(4096, 0.0f);
      for (int r = 0; r < 64; ++r) {
        for (int k = 0; k < 64; ++k) {
          float w = 0.0f;
          for (int dr = 0; dr < 4; ++dr) {
            for (int dc = 0; dc < 4; ++dc) {
              if (mask_data[slice_offset + (r * 4 + dr) * 256 + (k * 4 + dc)] > 0.0f) {
                w += 1.0f;
              }
            }
          }
          cov[(size_t)r * 64 + k] = w / 16.0f;
        }
      }
      exemplar_cov[(size_t)ex] = cov;
      for (int pass = 0; pass < 3 && total_weight <= 0.0f; ++pass) {
        for (int r = 0; r < 64; ++r) {
          for (int k = 0; k < 64; ++k) {
            const float w = cov[(size_t)r * 64 + k];
            bool use_cell;
            if (pass == 0) {
              use_cell = (w >= 0.999f);
              for (int nr = r - 1; use_cell && nr <= r + 1; ++nr) {
                for (int nk = k - 1; nk <= k + 1; ++nk) {
                  if (nr < 0 || nr > 63 || nk < 0 || nk > 63) continue;  // image border
                  if (cov[(size_t)nr * 64 + nk] < 0.5f) { use_cell = false; break; }
                }
              }
            } else if (pass == 1) {
              use_cell = (w >= 0.5f);
            } else {
              use_cell = (w > 0.1f);
            }
            if (!use_cell) continue;
            total_weight += w;
            size_t cell_offset = (size_t)r * 64 + k;
            for (int c = 0; c < 256; ++c) {
              proto_v[c] += w * embed_data[(size_t)c * 4096 + cell_offset];
            }
          }
        }
      }

      if (total_weight > 0.0f) {
        for (int c = 0; c < 256; ++c) {
          proto_v[c] /= total_weight;
        }
      } else {
        int k_pt = std::min(63, std::max(0, (int)(px / 16.0f)));
        int r_pt = std::min(63, std::max(0, (int)(py / 16.0f)));
        size_t cell_offset = (size_t)r_pt * 64 + k_pt;
        for (int c = 0; c < 256; ++c) {
          proto_v[c] = embed_data[(size_t)c * 4096 + cell_offset];
        }
      }

      // Extract Dense Convolutional Exemplar Kernel from img_values
      float sum_x = 0.0f, sum_y = 0.0f;
      float mask_cnt = 0.0f;
      for (int r = 0; r < 256; ++r) {
        for (int k = 0; k < 256; ++k) {
          if (mask_data[slice_offset + (size_t)r * 256 + k] > 0.0f) {
            sum_x += (float)(k * 4 + 2);
            sum_y += (float)(r * 4 + 2);
            mask_cnt += 1.0f;
          }
        }
      }
      float cen_x = (mask_cnt > 0.0f) ? (sum_x / mask_cnt) : px;
      float cen_y = (mask_cnt > 0.0f) ? (sum_y / mask_cnt) : py;
      float area_1024 = (mask_cnt > 0.0f) ? (mask_cnt * 16.0f) : 256.0f;
      float r_eq = std::sqrt(area_1024 / 3.14159265f);
      int rad = std::min(48, std::max(6, (int)std::round(r_eq)));

      float r_sq = (float)(rad * rad);
      float k_sum_w = 0.0f;
      float k_sum_tc[3] = {0.0f, 0.0f, 0.0f};

      struct RawKernelEntry {
        int dx, dy;
        float w;
        float raw_t[3];
      };
      std::vector<RawKernelEntry> raw_entries;
      size_t plane_size = 1024 * 1024;

      for (int dy = -rad; dy <= rad; ++dy) {
        int sy = std::max(0, std::min(1023, (int)std::round(cen_y) + dy));
        for (int dx = -rad; dx <= rad; ++dx) {
          float d_sq = (float)(dx * dx + dy * dy);
          if (d_sq <= r_sq) {
            int sx = std::max(0, std::min(1023, (int)std::round(cen_x) + dx));
            int r256 = sy / 4;
            int k256 = sx / 4;
            bool in_mask = (mask_cnt > 0.0f) && (mask_data[slice_offset + (size_t)r256 * 256 + k256] > 0.0f);
            float w = in_mask ? (1.0f - 0.5f * (d_sq / r_sq)) : 0.0f;
            if (w > 0.0f) {
              RawKernelEntry re;
              re.dx = dx;
              re.dy = dy;
              re.w = w;
              for (int c = 0; c < 3; ++c) {
                re.raw_t[c] = img_values[(size_t)c * plane_size + (size_t)sy * 1024 + sx];
                k_sum_tc[c] += w * re.raw_t[c];
              }
              k_sum_w += w;
              raw_entries.push_back(re);
            }
          }
        }
      }

      // Fallback to circular disk if mask was empty or too small
      if (raw_entries.size() < 10) {
        raw_entries.clear();
        k_sum_w = 0.0f;
        k_sum_tc[0] = k_sum_tc[1] = k_sum_tc[2] = 0.0f;
        for (int dy = -rad; dy <= rad; ++dy) {
          int sy = std::max(0, std::min(1023, (int)std::round(cen_y) + dy));
          for (int dx = -rad; dx <= rad; ++dx) {
            float d_sq = (float)(dx * dx + dy * dy);
            if (d_sq <= r_sq) {
              int sx = std::max(0, std::min(1023, (int)std::round(cen_x) + dx));
              float w = 1.0f - 0.5f * (d_sq / r_sq);
              RawKernelEntry re;
              re.dx = dx;
              re.dy = dy;
              re.w = w;
              for (int c = 0; c < 3; ++c) {
                re.raw_t[c] = img_values[(size_t)c * plane_size + (size_t)sy * 1024 + sx];
                k_sum_tc[c] += w * re.raw_t[c];
              }
              k_sum_w += w;
              raw_entries.push_back(re);
            }
          }
        }
      }

      if (k_sum_w < 1e-5f) k_sum_w = 1.0f;
      float mu_tc[3] = { k_sum_tc[0] / k_sum_w, k_sum_tc[1] / k_sum_w, k_sum_tc[2] / k_sum_w };

      float tmpl_std_sq = 0.0f;
      DenseExemplarKernel d_kernel;
      d_kernel.radius = rad;
      d_kernel.sum_w = k_sum_w;
      d_kernel.inv_sum_w = 1.0f / k_sum_w;

      for (const auto& re : raw_entries) {
        ZnccKernelEntry ke;
        ke.dx = re.dx;
        ke.dy = re.dy;
        ke.w = re.w;
        for (int c = 0; c < 3; ++c) {
          ke.t_zero[c] = re.raw_t[c] - mu_tc[c];
          tmpl_std_sq += re.w * ke.t_zero[c] * ke.t_zero[c];
        }
        d_kernel.entries.push_back(ke);
      }
      d_kernel.tmpl_std = std::sqrt(tmpl_std_sq);
      if (d_kernel.tmpl_std < 1e-6f) d_kernel.tmpl_std = 1.0f;
      build_zncc_spans(d_kernel);
      exemplar_dense_kernels.push_back(d_kernel);

      ort->ReleaseTensorTypeAndShapeInfo(iou_shape_info);
      ort->ReleaseValue(ex_dec_outputs[0]);
      ort->ReleaseValue(ex_dec_outputs[1]);
    } else {
      ort->ReleaseStatus(ex_dec_status);
      int k_pt = std::min(63, std::max(0, (int)(px / 16.0f)));
      int r_pt = std::min(63, std::max(0, (int)(py / 16.0f)));
      size_t cell_offset = (size_t)r_pt * 64 + k_pt;
      for (int c = 0; c < 256; ++c) {
        proto_v[c] = embed_data[(size_t)c * 4096 + cell_offset];
      }

      int k256 = std::min(255, std::max(0, (int)(px / 4.0f)));
      int r256 = std::min(255, std::max(0, (int)(py / 4.0f)));
      size_t cell_offset_256 = (size_t)r256 * 256 + k256;
      for (int c = 0; c < 32; ++c) {
        proto_hr0[c] = hr0_data[(size_t)c * 65536 + cell_offset_256];
      }

      int rad = 16;
      float r_sq = (float)(rad * rad);
      float k_sum_w = 0.0f;
      float k_sum_tc[3] = {0.0f, 0.0f, 0.0f};
      struct RawKernelEntry { int dx, dy; float w; float raw_t[3]; };
      std::vector<RawKernelEntry> raw_entries;
      size_t plane_size = 1024 * 1024;
      for (int dy = -rad; dy <= rad; ++dy) {
        int sy = std::max(0, std::min(1023, (int)std::round(py) + dy));
        for (int dx = -rad; dx <= rad; ++dx) {
          float d_sq = (float)(dx * dx + dy * dy);
          if (d_sq <= r_sq) {
            int sx = std::max(0, std::min(1023, (int)std::round(px) + dx));
            float w = 1.0f - 0.5f * (d_sq / r_sq);
            RawKernelEntry re;
            re.dx = dx; re.dy = dy; re.w = w;
            for (int c = 0; c < 3; ++c) {
              re.raw_t[c] = img_values[(size_t)c * plane_size + (size_t)sy * 1024 + sx];
              k_sum_tc[c] += w * re.raw_t[c];
            }
            k_sum_w += w;
            raw_entries.push_back(re);
          }
        }
      }
      if (k_sum_w < 1e-5f) k_sum_w = 1.0f;
      float mu_tc[3] = { k_sum_tc[0] / k_sum_w, k_sum_tc[1] / k_sum_w, k_sum_tc[2] / k_sum_w };
      float tmpl_std_sq = 0.0f;
      DenseExemplarKernel d_kernel;
      d_kernel.radius = rad;
      d_kernel.sum_w = k_sum_w;
      d_kernel.inv_sum_w = 1.0f / k_sum_w;
      for (const auto& re : raw_entries) {
        ZnccKernelEntry ke;
        ke.dx = re.dx; ke.dy = re.dy; ke.w = re.w;
        for (int c = 0; c < 3; ++c) {
          ke.t_zero[c] = re.raw_t[c] - mu_tc[c];
          tmpl_std_sq += re.w * ke.t_zero[c] * ke.t_zero[c];
        }
        d_kernel.entries.push_back(ke);
      }
      d_kernel.tmpl_std = std::sqrt(tmpl_std_sq);
      if (d_kernel.tmpl_std < 1e-6f) d_kernel.tmpl_std = 1.0f;
      build_zncc_spans(d_kernel);
      exemplar_dense_kernels.push_back(d_kernel);
    }

    ort->ReleaseValue(ex_pts_tensor);
    ort->ReleaseValue(ex_lbl_tensor);

    // Normalize semantic prototype to unit norm
    float proto_norm_sq = 0.0f;
    for (int c = 0; c < 256; ++c) {
      proto_norm_sq += proto_v[c] * proto_v[c];
    }
    float proto_norm = std::sqrt(proto_norm_sq);
    if (proto_norm < 1e-8f) proto_norm = 1.0f;
    for (int c = 0; c < 256; ++c) {
      proto_v[c] /= proto_norm;
    }
    exemplar_prototypes.push_back(proto_v);

    // Normalize high-res prototype to unit norm
    float hr0_norm_sq = 0.0f;
    for (int c = 0; c < 32; ++c) {
      hr0_norm_sq += proto_hr0[c] * proto_hr0[c];
    }
    float hr0_norm = std::sqrt(hr0_norm_sq);
    if (hr0_norm < 1e-8f) hr0_norm = 1.0f;
    for (int c = 0; c < 32; ++c) {
      proto_hr0[c] /= hr0_norm;
    }
    exemplar_prototypes_hr0.push_back(proto_hr0);
  }

    if (!exemplar_areas.empty()) {
      float sum_area = 0.0f;
      int cnt_area = 0;
      for (float a : exemplar_areas) {
        if (a > 5.0f) {
          sum_area += a;
          cnt_area++;
          if (a < min_ex_area) min_ex_area = a;
          if (a > max_ex_area) max_ex_area = a;
        }
      }
      if (cnt_area > 0) avg_ex_area = sum_area / cnt_area;
    }
    if (min_ex_area > max_ex_area) {
      min_ex_area = std::max(5.0f, avg_ex_area * 0.40f);
      max_ex_area = std::max(min_ex_area, avg_ex_area * 2.20f);
    }
  }

  // Inverse norm of every 64x64 embedding cell, shared by the negative extraction and
  // by the relevance score used to pick the active prototypes.
  std::vector<float> cell_inv_norm(4096, 0.0f);
  for (int cell = 0; cell < 4096; ++cell) {
    float sq = 0.0f;
    for (int c = 0; c < 256; ++c) {
      float v = embed_data[(size_t)c * 4096 + cell];
      sq += v * v;
    }
    cell_inv_norm[cell] = (sq > 1e-16f) ? 1.0f / std::sqrt(sq) : 0.0f;
  }
  auto cell_cos = [&](const std::vector<float>& pv, int cell) -> float {
    float dot = 0.0f;
    for (int c = 0; c < 256; ++c) dot += pv[c] * embed_data[(size_t)c * 4096 + cell];
    return dot * cell_inv_norm[cell];
  };

  // 3b. Negative (background) prototypes. For each clicked exemplar, the background is
  // sampled in a ring around its mask: cells inside a box padded by half the object
  // size (at least 2 cells) that are neither covered by nor adjacent to any exemplar
  // mask of this image. Cells that look as much like the object as the exemplar's own
  // mask does are skipped, because in crowded scenes the ring also holds other,
  // unclicked instances of the class. The remaining cells are
  // averaged into one unit-norm vector per exemplar. A negative that is nearly the
  // same as the positive (cosine >= 0.95) carries no information and is dropped.
  std::vector<std::vector<float>> new_negatives;
  if (use_negatives && !exemplar_cov.empty()) {
    std::vector<unsigned char> near_obj(4096, 0);
    for (const auto& cv : exemplar_cov) {
      if (cv.size() != 4096) continue;
      for (int r = 0; r < 64; ++r) {
        for (int k = 0; k < 64; ++k) {
          if (cv[(size_t)r * 64 + k] <= 0.0f) continue;
          for (int nr = std::max(0, r - 1); nr <= std::min(63, r + 1); ++nr)
            for (int nk = std::max(0, k - 1); nk <= std::min(63, k + 1); ++nk)
              near_obj[(size_t)nr * 64 + nk] = 1;
        }
      }
    }
    for (size_t ex = 0; ex < exemplar_cov.size() && ex < exemplar_prototypes.size(); ++ex) {
      const std::vector<float>& cv = exemplar_cov[ex];
      if (cv.size() != 4096) continue;
      int r_min = 64, r_max = -1, k_min = 64, k_max = -1;
      for (int r = 0; r < 64; ++r) {
        for (int k = 0; k < 64; ++k) {
          if (cv[(size_t)r * 64 + k] > 0.0f) {
            r_min = std::min(r_min, r); r_max = std::max(r_max, r);
            k_min = std::min(k_min, k); k_max = std::max(k_max, k);
          }
        }
      }
      if (r_max < 0) continue;
      const int extent = std::max(r_max - r_min + 1, k_max - k_min + 1);
      const int pad = std::max(2, (int)std::ceil(0.5 * extent));
      const std::vector<float>& pos = exemplar_prototypes[ex];
      // "Looks like the object" is judged against the exemplar itself: the median cosine
      // between its prototype and the cells its mask covers fully (half-covered cells
      // when none is), minus 0.05, and never below sim_threshold. Rim cells are left out
      // because they mix in the background and would pull the reference down. A
      // background that resembles the object but less than the object resembles itself
      // is therefore still learned as a negative.
      std::vector<float> own;
      for (int pass = 0; pass < 2 && own.empty(); ++pass) {
        const float min_cov = (pass == 0) ? 0.999f : 0.5f;
        for (int cell = 0; cell < 4096; ++cell) {
          if (cv[cell] >= min_cov && cell_inv_norm[cell] > 0.0f) own.push_back(cell_cos(pos, cell));
        }
      }
      float obj_cut = (float)sim_threshold;
      if (!own.empty()) {
        std::nth_element(own.begin(), own.begin() + own.size() / 2, own.end());
        obj_cut = std::max(obj_cut, own[own.size() / 2] - 0.05f);
      }
      std::vector<float> neg(256, 0.0f);
      int n_cells = 0;
      for (int r = std::max(0, r_min - pad); r <= std::min(63, r_max + pad); ++r) {
        for (int k = std::max(0, k_min - pad); k <= std::min(63, k_max + pad); ++k) {
          const int cell = r * 64 + k;
          if (near_obj[cell] || cell_inv_norm[cell] <= 0.0f) continue;
          if (cell_cos(pos, cell) >= obj_cut) continue;
          for (int c = 0; c < 256; ++c) neg[c] += embed_data[(size_t)c * 4096 + cell];
          ++n_cells;
        }
      }
      if (n_cells < 4) continue;
      float nsq = 0.0f;
      for (int c = 0; c < 256; ++c) nsq += neg[c] * neg[c];
      if (nsq <= 1e-16f) continue;
      const float inv = 1.0f / std::sqrt(nsq);
      float pn = 0.0f;
      for (int c = 0; c < 256; ++c) { neg[c] *= inv; pn += neg[c] * pos[c]; }
      if (pn >= 0.95f) continue;
      new_negatives.push_back(neg);
    }
  }

  // Prototype bank and active set. The bank is this image's own exemplars followed by
  // every prototype carried over from previous images (up to `max_prototypes`, which R
  // compacts by farthest-point sampling), and it is what gets returned, so the memory
  // keeps growing across images instead of being truncated to 8. Only `max_active`
  // prototypes take part in the matching on this image: the freshly clicked exemplars
  // first (a new click must change the similarity map), then the carried prototypes
  // most relevant to this image, scored by the mean of their top-32 cosine
  // similarities over the 64x64 embedding grid. Picking the relevant ones keeps the
  // dense ZNCC cost of feat_res > 256 bounded and stops prototypes learned on another
  // background (e.g. blue paper) from firing on this one (e.g. soil). With no carried
  // prototypes this is the previous behaviour: the first 8 exemplars.
  const size_t n_new = exemplar_prototypes.size();
  std::vector<std::vector<float>> bank_sem = exemplar_prototypes;
  std::vector<std::vector<float>> bank_hr0 = exemplar_prototypes_hr0;
  std::vector<DenseExemplarKernel> bank_dense = exemplar_dense_kernels;
  for (size_t i = 0; i < carried_prototypes.size(); ++i) bank_sem.push_back(carried_prototypes[i]);
  for (size_t i = 0; i < carried_prototypes_hr0.size(); ++i) bank_hr0.push_back(carried_prototypes_hr0[i]);
  for (size_t i = 0; i < carried_dense_kernels.size(); ++i) bank_dense.push_back(carried_dense_kernels[i]);
  const size_t n_bank = bank_sem.size();
  const size_t active_cap = (size_t)std::max(1, max_active);

  std::vector<int> active_idx;
  for (size_t i = 0; i < n_new && active_idx.size() < active_cap; ++i) active_idx.push_back((int)i);
  if (active_idx.size() < active_cap && n_bank > n_new) {
    std::vector<int> cand;
    for (size_t i = n_new; i < n_bank; ++i) cand.push_back((int)i);
    const size_t n_free = active_cap - active_idx.size();
    if (cand.size() > n_free) {
      const size_t top_k = 32;
      std::vector<float> cand_score(cand.size(), -1.0f);
      #pragma omp parallel for schedule(static)
      for (int ci = 0; ci < (int)cand.size(); ++ci) {
        const std::vector<float>& pv = bank_sem[cand[ci]];
        if (pv.size() < 256) continue;
        std::vector<float> sims(4096);
        for (int cell = 0; cell < 4096; ++cell) {
          float dot = 0.0f;
          for (int c = 0; c < 256; ++c) dot += pv[c] * embed_data[(size_t)c * 4096 + cell];
          sims[cell] = dot * cell_inv_norm[cell];
        }
        std::partial_sort(sims.begin(), sims.begin() + top_k, sims.end(), std::greater<float>());
        float acc = 0.0f;
        for (size_t k = 0; k < top_k; ++k) acc += sims[k];
        cand_score[ci] = acc / (float)top_k;
      }
      std::vector<int> ord(cand.size());
      for (size_t k = 0; k < ord.size(); ++k) ord[k] = (int)k;
      std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return cand_score[a] > cand_score[b]; });
      std::vector<int> picked;
      for (size_t k = 0; k < n_free; ++k) picked.push_back(cand[ord[k]]);
      cand.swap(picked);
    }
    for (size_t k = 0; k < cand.size() && active_idx.size() < active_cap; ++k) active_idx.push_back(cand[k]);
  }

  exemplar_prototypes.clear();
  for (int idx : active_idx) exemplar_prototypes.push_back(bank_sem[idx]);
  exemplar_prototypes_hr0.clear();
  if (bank_hr0.size() == n_bank) {
    for (int idx : active_idx) exemplar_prototypes_hr0.push_back(bank_hr0[idx]);
  } else {
    for (size_t i = 0; i < bank_hr0.size() && exemplar_prototypes_hr0.size() < active_cap; ++i)
      exemplar_prototypes_hr0.push_back(bank_hr0[i]);
  }
  exemplar_dense_kernels.clear();
  if (bank_dense.size() == n_bank) {
    for (int idx : active_idx) exemplar_dense_kernels.push_back(bank_dense[idx]);
  } else {
    // Kernels not aligned with the semantic prototypes (some were not serialized):
    // keep the previous behaviour of using the first ones available.
    for (size_t i = 0; i < bank_dense.size() && exemplar_dense_kernels.size() < active_cap; ++i)
      exemplar_dense_kernels.push_back(bank_dense[i]);
  }

  // Negative bank (this image's first, then the carried ones) and its active set: the
  // negatives of this image plus the carried negatives most present in it, scored like
  // the positives (mean of the top-32 cosines over the grid), up to max_active.
  std::vector<std::vector<float>> bank_neg = new_negatives;
  for (size_t i = 0; i < carried_negatives.size(); ++i) bank_neg.push_back(carried_negatives[i]);
  std::vector<std::vector<float>> active_negatives;
  if (use_negatives && !bank_neg.empty()) {
    const size_t n_new_neg = new_negatives.size();
    for (size_t i = 0; i < n_new_neg && active_negatives.size() < active_cap; ++i)
      active_negatives.push_back(bank_neg[i]);
    if (active_negatives.size() < active_cap && bank_neg.size() > n_new_neg) {
      const size_t n_cand = bank_neg.size() - n_new_neg;
      std::vector<float> score(n_cand, -1.0f);
      const size_t top_k = 32;
      #pragma omp parallel for schedule(static)
      for (int ci = 0; ci < (int)n_cand; ++ci) {
        const std::vector<float>& nv = bank_neg[n_new_neg + (size_t)ci];
        std::vector<float> sims(4096);
        for (int cell = 0; cell < 4096; ++cell) sims[cell] = cell_cos(nv, cell);
        std::partial_sort(sims.begin(), sims.begin() + top_k, sims.end(), std::greater<float>());
        float acc = 0.0f;
        for (size_t k = 0; k < top_k; ++k) acc += sims[k];
        score[ci] = acc / (float)top_k;
      }
      std::vector<int> ord(n_cand);
      for (size_t k = 0; k < n_cand; ++k) ord[k] = (int)k;
      std::stable_sort(ord.begin(), ord.end(), [&](int a, int b) { return score[a] > score[b]; });
      for (size_t k = 0; k < n_cand && active_negatives.size() < active_cap; ++k)
        active_negatives.push_back(bank_neg[n_new_neg + (size_t)ord[k]]);
    }
  }
  const int num_negs = (int)active_negatives.size();

  // 4. Compute Cosine Similarity Heatmap with Multi-Prototype Max-Pooling (64x64 base):
  // the score of a cell is its highest cosine with the active (positive) prototypes.
  // When negative prototypes are active, a cell that is closer to a learned background
  // than to the object is pushed down by four times the excess,
  // score = pos - 4 * max(0, neg - pos), so it falls below sim_threshold instead of
  // being proposed. Cells that look more like the object than like any background keep
  // their score unchanged. With a factor of 1 a background almost as similar to the
  // object as the object itself (cosine ~0.9) still crossed the threshold in synthetic
  // tests; 4 removed it without dropping any object cell.
  const float kNegPenalty = 4.0f;
  std::vector<float> sim_grid(64 * 64, 0.0f);
  int num_protos = (int)exemplar_prototypes.size();

  for (int r = 0; r < 64; ++r) {
    for (int k = 0; k < 64; ++k) {
      size_t cell_offset = (size_t)r * 64 + k;

      float cell_norm_sq = 0.0f;
      for (int c = 0; c < 256; ++c) {
        float val = embed_data[(size_t)c * 4096 + cell_offset];
        cell_norm_sq += val * val;
      }
      float cell_norm = std::sqrt(cell_norm_sq);

      float max_sim = -1.0f;
      if (cell_norm > 1e-8f) {
        for (int p = 0; p < num_protos; ++p) {
          float dot = 0.0f;
          const float* p_vec = exemplar_prototypes[p].data();
          for (int c = 0; c < 256; ++c) {
            dot += p_vec[c] * embed_data[(size_t)c * 4096 + cell_offset];
          }
          float sim = dot / cell_norm;
          if (sim > max_sim) {
            max_sim = sim;
          }
        }
        if (num_negs > 0) {
          float max_neg = -1.0f;
          for (int q = 0; q < num_negs; ++q) {
            float dot = 0.0f;
            const float* n_vec = active_negatives[q].data();
            for (int c = 0; c < 256; ++c) {
              dot += n_vec[c] * embed_data[(size_t)c * 4096 + cell_offset];
            }
            float sim = dot / cell_norm;
            if (sim > max_neg) max_neg = sim;
          }
          if (max_neg > max_sim) max_sim -= kNegPenalty * (max_neg - max_sim);
        }
      } else {
        max_sim = 0.0f;
      }

      sim_grid[cell_offset] = max_sim;
    }
  }

  // 5. Build similarity grid at target resolution (feat_res: 64, 128, 256, 512, 1024)
  int max_dim = (feat_res > 64) ? feat_res : 64;
  int sim_w, sim_h;
  if (orig_w >= orig_h) {
    sim_w = max_dim;
    sim_h = std::max(16, (int)std::round((double)max_dim * orig_h / orig_w));
  } else {
    sim_h = max_dim;
    sim_w = std::max(16, (int)std::round((double)max_dim * orig_w / orig_h));
  }
  Rcpp::NumericMatrix sim_mat(sim_w, sim_h);

  int grid_res = (feat_res > 64) ? feat_res : 64;
  std::vector<float> peak_grid;

  // The dense stride-1 path needs ZNCC templates. With only carried-over prototypes and
  // no serialized kernels there are none, and the dense pass would scan 1M pixels only
  // to return an all-zero map (and therefore zero instances). Fall back to the 256 path
  // instead of silently producing nothing.
  if (grid_res > 256 && exemplar_dense_kernels.empty()) {
    Rcpp::warning("PerSAM: no dense exemplar kernels available for feat_res = 1024 "
                  "(prototypes were supplied without serialized kernels); "
                  "falling back to feat_res = 256.");
    grid_res = 256;
  }

  if (grid_res <= 64) {
    // Mode 1: Fast 64x64 ViT path (blazing fast, ideal for large objects like people, leaves)
    peak_grid = sim_grid;
    for (int oy = 0; oy < sim_h; ++oy) {
      float src_y = (oy + 0.5f) / (float)sim_h * 64.0f - 0.5f;
      int y0 = std::max(0, std::min(63, (int)std::floor(src_y)));
      int y1 = std::max(0, std::min(63, y0 + 1));
      float dy = src_y - (float)y0;
      for (int ox = 0; ox < sim_w; ++ox) {
        float src_x = (ox + 0.5f) / (float)sim_w * 64.0f - 0.5f;
        int x0 = std::max(0, std::min(63, (int)std::floor(src_x)));
        int x1 = std::max(0, std::min(63, x0 + 1));
        float dx = src_x - (float)x0;

        float v00 = sim_grid[(size_t)y0 * 64 + x0];
        float v01 = sim_grid[(size_t)y0 * 64 + x1];
        float v10 = sim_grid[(size_t)y1 * 64 + x0];
        float v11 = sim_grid[(size_t)y1 * 64 + x1];

        sim_mat(ox, oy) = (1.0f - dy) * ((1.0f - dx) * v00 + dx * v01) +
                          dy * ((1.0f - dx) * v10 + dx * v11);
      }
    }
  } else if (grid_res <= 256) {
    // Mode 2: Multi-scale 256x256 feature path (SAM 2.1 high_res_feats_0 stride 4)
    std::vector<float> sim_grid_256(256 * 256, 0.0f);
    for (int r = 0; r < 256; ++r) {
      // Bilinear interpolation of semantic similarity from 64x64 embed
      float src_r = (r + 0.5f) * 0.25f - 0.5f;
      int r0 = std::max(0, std::min(63, (int)std::floor(src_r)));
      int r1 = std::max(0, std::min(63, r0 + 1));
      float dr = src_r - (float)r0;

      for (int k = 0; k < 256; ++k) {
        float src_k = (k + 0.5f) * 0.25f - 0.5f;
        int k0 = std::max(0, std::min(63, (int)std::floor(src_k)));
        int k1 = std::max(0, std::min(63, k0 + 1));
        float dk = src_k - (float)k0;

        float v00 = sim_grid[(size_t)r0 * 64 + k0];
        float v01 = sim_grid[(size_t)r0 * 64 + k1];
        float v10 = sim_grid[(size_t)r1 * 64 + k0];
        float v11 = sim_grid[(size_t)r1 * 64 + k1];
        float sem_val = (1.0f - dr) * ((1.0f - dk) * v00 + dk * v01) +
                        dr * ((1.0f - dk) * v10 + dk * v11);

        // High-precision 256x256 semantic spatial interpolation (free of background edge noise)
        size_t cell_offset = (size_t)r * 256 + k;
        sim_grid_256[cell_offset] = sem_val;
      }
    }

    // Fill aspect-ratio aligned sim_mat directly:
    for (int oy = 0; oy < sim_h; ++oy) {
      float src_y = (oy + 0.5f) / (float)sim_h * 256.0f - 0.5f;
      int y0 = std::max(0, std::min(255, (int)std::floor(src_y)));
      int y1 = std::max(0, std::min(255, y0 + 1));
      float dy = src_y - (float)y0;
      for (int ox = 0; ox < sim_w; ++ox) {
        float src_x = (ox + 0.5f) / (float)sim_w * 256.0f - 0.5f;
        int x0 = std::max(0, std::min(255, (int)std::floor(src_x)));
        int x1 = std::max(0, std::min(255, x0 + 1));
        float dx = src_x - (float)x0;

        float v00 = sim_grid_256[(size_t)y0 * 256 + x0];
        float v01 = sim_grid_256[(size_t)y0 * 256 + x1];
        float v10 = sim_grid_256[(size_t)y1 * 256 + x0];
        float v11 = sim_grid_256[(size_t)y1 * 256 + x1];

        sim_mat(ox, oy) = (1.0f - dy) * ((1.0f - dx) * v00 + dx * v01) +
                          dy * ((1.0f - dx) * v10 + dx * v11);
      }
    }

    peak_grid = std::move(sim_grid_256);
  } else {
    // Mode 3: Dense Stride-1 Convolutional Exemplar Path (1024x1024)
    // Resolves small touching grains, seeds, and micro-objects with pixel-level precision
    grid_res = 1024;
    size_t plane_size = 1024 * 1024;

    std::vector<float> vit_1024(plane_size, 0.0f);
    for (int y = 0; y < 1024; ++y) {
      float src_y = (y + 0.5f) * (64.0f / 1024.0f) - 0.5f;
      int y0 = std::max(0, std::min(63, (int)std::floor(src_y)));
      int y1 = std::max(0, std::min(63, y0 + 1));
      float dy = src_y - (float)y0;

      for (int x = 0; x < 1024; ++x) {
        float src_x = (x + 0.5f) * (64.0f / 1024.0f) - 0.5f;
        int x0 = std::max(0, std::min(63, (int)std::floor(src_x)));
        int x1 = std::max(0, std::min(63, x0 + 1));
        float dx = src_x - (float)x0;

        float v00 = sim_grid[(size_t)y0 * 64 + x0];
        float v01 = sim_grid[(size_t)y0 * 64 + x1];
        float v10 = sim_grid[(size_t)y1 * 64 + x0];
        float v11 = sim_grid[(size_t)y1 * 64 + x1];

        vit_1024[(size_t)y * 1024 + x] = (1.0f - dy) * ((1.0f - dx) * v00 + dx * v01) +
                                         dy * ((1.0f - dx) * v10 + dx * v11);
      }
    }

    float vit_thresh = std::max(0.15f, (float)sim_threshold * 0.50f);
    std::vector<float> dense_out(plane_size, 0.0f);

    const float* img_c0 = img_values.data();
    const float* img_c1 = img_values.data() + plane_size;
    const float* img_c2 = img_values.data() + 2 * plane_size;
    int num_kernels = (int)exemplar_dense_kernels.size();

    // Direct evaluation costs O(pixels x radius^2). For the small templates this mode
    // is meant for -- grains, seeds and spores give radii of 6 to 15 -- it is cheap
    // (0.4s or less, measured). It becomes the dominant stage only once the exemplar is
    // large: at the radius cap of 48 it takes 5.3s, against 3.4s when the same six
    // correlations are evaluated as products of spectra (1.57x, identical instances).
    // The FFT path is therefore gated on the radius rather than used unconditionally:
    // below the gate it would only add transform overhead. When it does run, the
    // interior is already filled in and the loop below finishes the border frame,
    // where sampling clamps and the two methods would not agree. If FFTW is
    // unavailable the direct path still handles everything.
    int fft_rad = 0;
    for (int p = 0; p < num_kernels; ++p) {
      fft_rad = std::max(fft_rad, exemplar_dense_kernels[p].radius);
    }
    int fft_min_radius = 20;
    {
      const char* ev = std::getenv("PLIMAN_ZNCC_FFT_MIN_RADIUS");
      if (ev != NULL) {
        long v = std::strtol(ev, NULL, 10);
        if (v >= 0 && v <= 4096) fft_min_radius = (int)v;
      }
    }
    bool fft_done = false;
    if (num_kernels > 0 && fft_rad >= fft_min_radius) {
      fft_done = dense_zncc_fft(img_c0, img_c1, img_c2, 1024, 1024,
                                (unsigned long long)cur_img_key,
                                exemplar_dense_kernels, vit_1024, vit_thresh,
                                dense_out);
    }

    #pragma omp parallel for schedule(dynamic, 16)
    for (int y = 0; y < 1024; ++y) {
      for (int x = 0; x < 1024; ++x) {
        float v_sim = vit_1024[(size_t)y * 1024 + x];
        if (v_sim < vit_thresh) continue;

        // Interior pixels already carry their value when the FFT path ran.
        if (fft_done) {
          bool interior = true;
          for (int p = 0; p < num_kernels; ++p) {
            const int rr = exemplar_dense_kernels[p].radius;
            if (!(x >= rr && x < 1024 - rr && y >= rr && y < 1024 - rr)) {
              interior = false;
              break;
            }
          }
          if (interior) continue;
        }

        float max_zncc = 0.0f;
        for (int p = 0; p < num_kernels; ++p) {
          const DenseExemplarKernel& dk = exemplar_dense_kernels[p];
          int rad = dk.radius;
          size_t num_k_entries = dk.entries.size();

          float dot = 0.0f;
          float s0 = 0.0f, s1 = 0.0f, s2 = 0.0f;
          float sq0 = 0.0f, sq1 = 0.0f, sq2 = 0.0f;

          if (x >= rad && x < 1024 - rad && y >= rad && y < 1024 - rad) {
            // Interior fast path. Walking the kernel as runs of consecutive dx turns
            // the per-entry gather over a disk into contiguous streaming loads from
            // both the image planes and the packed weight arrays, which is what the
            // compiler needs to vectorize this loop. The weights carry w * t_zero
            // premultiplied, so the dot product costs one multiply-add per channel.
            const size_t center_idx = (size_t)y * 1024 + x;
            const float* w_arr = dk.w_arr.data();
            const float* wt_arr = dk.wt_arr.data();
            const size_t n_spans = dk.spans.size();
            for (size_t sp = 0; sp < n_spans; ++sp) {
              const ZnccSpan& S = dk.spans[sp];
              const size_t base = center_idx + (size_t)S.dy * 1024 + S.dx0;
              const float* p0 = img_c0 + base;
              const float* p1 = img_c1 + base;
              const float* p2 = img_c2 + base;
              const float* wp = w_arr + S.off;
              const float* tp = wt_arr + S.off * 3;
              const int len = S.len;
              #pragma omp simd reduction(+:dot,s0,s1,s2,sq0,sq1,sq2)
              for (int k = 0; k < len; ++k) {
                const float i0 = p0[k];
                const float i1 = p1[k];
                const float i2 = p2[k];
                const float w = wp[k];
                dot += i0 * tp[3 * k] + i1 * tp[3 * k + 1] + i2 * tp[3 * k + 2];
                const float wi0 = w * i0;
                const float wi1 = w * i1;
                const float wi2 = w * i2;
                s0 += wi0;
                s1 += wi1;
                s2 += wi2;
                sq0 += wi0 * i0;
                sq1 += wi1 * i1;
                sq2 += wi2 * i2;
              }
            }
          } else {
            // Border pixels need per-sample clamping, which breaks contiguity; they are
            // a thin frame of the image, so the original entry walk is kept for them.
            for (size_t k = 0; k < num_k_entries; ++k) {
              const ZnccKernelEntry& ke = dk.entries[k];
              int px = std::max(0, std::min(1023, x + ke.dx));
              int py = std::max(0, std::min(1023, y + ke.dy));
              size_t idx = (size_t)py * 1024 + px;
              float i0 = img_c0[idx];
              float i1 = img_c1[idx];
              float i2 = img_c2[idx];
              float w = ke.w;

              dot += w * (i0 * ke.t_zero[0] + i1 * ke.t_zero[1] + i2 * ke.t_zero[2]);
              s0 += w * i0;
              s1 += w * i1;
              s2 += w * i2;
              sq0 += w * i0 * i0;
              sq1 += w * i1 * i1;
              sq2 += w * i2 * i2;
            }
          }

          float var = (sq0 - s0 * s0 * dk.inv_sum_w) +
                      (sq1 - s1 * s1 * dk.inv_sum_w) +
                      (sq2 - s2 * s2 * dk.inv_sum_w);
          float patch_std = std::sqrt(std::max(1e-6f, var));
          float zncc = dot / (patch_std * dk.tmpl_std);
          if (zncc > max_zncc) max_zncc = zncc;
        }

        if (max_zncc > 0.0f) {
          dense_out[(size_t)y * 1024 + x] = v_sim * max_zncc;
        }
      }
    }

    for (int oy = 0; oy < sim_h; ++oy) {
      int sy = std::min(1023, std::max(0, (int)std::round((oy + 0.5f) / (float)sim_h * 1024.0f - 0.5f)));
      for (int ox = 0; ox < sim_w; ++ox) {
        int sx = std::min(1023, std::max(0, (int)std::round((ox + 0.5f) / (float)sim_w * 1024.0f - 0.5f)));
        sim_mat(ox, oy) = dense_out[(size_t)sy * 1024 + sx];
      }
    }

    peak_grid = std::move(dense_out);
  }

  float cell_size = 1024.0f / (float)grid_res;

  // 6. Detect Local Maxima (Peaks) on peak_grid
  struct CandPeak {
    int r;
    int k;
    float sim;
    float px;
    float py;
  };
  std::vector<CandPeak> cand_peaks;

  float peak_thresh = (float)sim_threshold;
  if (grid_res >= 512) {
    float max_peak_val = 0.0f;
    for (float v : peak_grid) {
      if (v > max_peak_val) max_peak_val = v;
    }
    if (max_peak_val > 0.0f) {
      peak_thresh = std::min((float)sim_threshold, max_peak_val * (float)sim_threshold);
    }
  }

  for (int r = 1; r < grid_res - 1; ++r) {
    for (int k = 1; k < grid_res - 1; ++k) {
      float cur_sim = peak_grid[(size_t)r * grid_res + k];
      if (cur_sim < peak_thresh) continue;

      bool is_peak = true;
      for (int dr = -1; dr <= 1; ++dr) {
        for (int dc = -1; dc <= 1; ++dc) {
          if (dr == 0 && dc == 0) continue;
          if (peak_grid[(size_t)(r + dr) * grid_res + (k + dc)] > cur_sim) {
            is_peak = false;
            break;
          }
        }
        if (!is_peak) break;
      }
      if (is_peak) {
        float px = ((float)k + 0.5f) * cell_size;
        float py = ((float)r + 0.5f) * cell_size;
        cand_peaks.push_back({ r, k, cur_sim, px, py });
      }
    }
  }

  std::sort(cand_peaks.begin(), cand_peaks.end(), [](const CandPeak& a, const CandPeak& b) {
    return a.sim > b.sim;
  });

  // Spatial NMS on candidate peaks (min_dist proportionally scaled to 1024-space)
  float min_dist_1024 = (float)(min_dist * 1024.0 / std::max(orig_w, orig_h));
  float grid_min_dist = min_dist_1024 / cell_size;
  if (grid_min_dist < 1.0f) grid_min_dist = 1.0f;

  std::vector<CandPeak> accepted_peaks;
  if (num_exemplars > 0) {
    int num_ex = (int)exemplar_x.size();
    for (int ex = 0; ex < num_ex; ++ex) {
      float px = (float)(exemplar_x[ex] / orig_w * 1024.0);
      float py = (float)(exemplar_y[ex] / orig_h * 1024.0);
      int ek = std::max(0, std::min(grid_res - 1, (int)std::round(exemplar_x[ex] / orig_w * (double)grid_res)));
      int er = std::max(0, std::min(grid_res - 1, (int)std::round(exemplar_y[ex] / orig_h * (double)grid_res)));
      float sim = peak_grid[(size_t)er * grid_res + ek];
      accepted_peaks.push_back({ er, ek, std::max(1.0f, sim), px, py });
    }
  }

  // Spatial NMS over candidate peaks. Comparing each candidate against every accepted
  // peak is O(N_cand x N_accepted), which dominates on dense scenes (thousands of
  // peaks). Bucket accepted peaks into a grid of cells of side grid_min_dist: any peak
  // closer than grid_min_dist must lie in the same or an adjacent cell, so only the 3x3
  // neighbourhood needs checking. Identical acceptance decisions, O(N) cost.
  {
    const float cell = (grid_min_dist > 1.0f) ? grid_min_dist : 1.0f;
    const int n_cells = std::max(1, (int)std::ceil((double)grid_res / (double)cell) + 1);
    std::map<int, std::vector<size_t> > buckets;
    const float min_dist_sq = grid_min_dist * grid_min_dist;

    auto bucket_key = [n_cells](int cr, int ck) { return cr * n_cells + ck; };

    auto insert_peak = [&](size_t idx, int r, int k) {
      int cr = std::min(n_cells - 1, std::max(0, (int)((float)r / cell)));
      int ck = std::min(n_cells - 1, std::max(0, (int)((float)k / cell)));
      buckets[bucket_key(cr, ck)].push_back(idx);
    };

    for (size_t j = 0; j < accepted_peaks.size(); ++j) {
      insert_peak(j, accepted_peaks[j].r, accepted_peaks[j].k);
    }

    for (size_t i = 0; i < cand_peaks.size(); ++i) {
      const int r = cand_peaks[i].r;
      const int k = cand_peaks[i].k;
      int cr = std::min(n_cells - 1, std::max(0, (int)((float)r / cell)));
      int ck = std::min(n_cells - 1, std::max(0, (int)((float)k / cell)));

      bool suppressed = false;
      for (int dr_c = -1; dr_c <= 1 && !suppressed; ++dr_c) {
        for (int dk_c = -1; dk_c <= 1 && !suppressed; ++dk_c) {
          int nr = cr + dr_c, nk = ck + dk_c;
          if (nr < 0 || nk < 0 || nr >= n_cells || nk >= n_cells) continue;
          auto it_b = buckets.find(bucket_key(nr, nk));
          if (it_b == buckets.end()) continue;
          const std::vector<size_t>& cell_items = it_b->second;
          for (size_t q = 0; q < cell_items.size(); ++q) {
            const CandPeak& ap = accepted_peaks[cell_items[q]];
            float dr = (float)(r - ap.r);
            float dc = (float)(k - ap.k);
            if (dr * dr + dc * dc < min_dist_sq) { suppressed = true; break; }
          }
        }
      }

      if (!suppressed) {
        accepted_peaks.push_back(cand_peaks[i]);
        insert_peak(accepted_peaks.size() - 1, r, k);
        if (max_objects > 0 && (int)accepted_peaks.size() >= max_objects) break;
      }
    }
  }

  // 7. Run SAM 2.1 Decoder for Each Accepted Peak (OpenMP Parallelized)
  struct PersamInst {
    double x1, y1, x2, y2;
    float sim_score;
    float iou_pred;
    std::vector<uint8_t> bin_mask;
    int min_c, max_c, min_r, max_r;
    int fg_count;
    bool valid;
  };

  int num_peaks = (int)accepted_peaks.size();
  std::vector<PersamInst> raw_instances(num_peaks);
  for (int p = 0; p < num_peaks; ++p) {
    raw_instances[p].valid = false;
  }

  // 7. Decode every accepted peak.
  //
  // The SAM 2.1 decoder accepts a prompt batch (`num_labels` is dynamic in the exported
  // graph), so B prompts go out in ONE Run instead of one Run per peak. The former
  // scheme pushed peaks through an OpenMP loop against a deliberately single-threaded
  // decoder session: it paid the full per-call overhead N times and gave each call one
  // core. Batching hands ORT one large GEMM per batch with the whole thread budget, and
  // is what makes a GPU decoder session worthwhile at all (one submission per batch
  // instead of N concurrent ones from many host threads).
  //
  // Mask selection and binarization are the former logic unchanged, applied to each
  // slice of the batch, so the instances produced are identical.

  // Scores one decoded prompt and, if it survives, stores it in raw_instances[p].
  // `mask_slice` points at this prompt's num_masks x 256 x 256 logits, `iou_slice` at
  // its num_masks predicted IoUs.
  auto process_prompt = [&](int p, const float* mask_slice, const float* iou_slice,
                            int num_masks, float cand_px, float cand_py) {
    int best_idx = 0;
    float best_score = -1e9f;
    for (int m = 0; m < num_masks; ++m) {
      const size_t offset = (size_t)m * mask_h * mask_w;
      int fg_c = 0;
      float sum_r = 0.0f, sum_c = 0.0f;
      for (int r = 0; r < mask_h; ++r) {
        const size_t roff = (size_t)r * mask_w;
        for (int c = 0; c < mask_w; ++c) {
          if (mask_slice[offset + roff + c] > 0.0f) {
            fg_c++;
            sum_r += (float)r;
            sum_c += (float)c;
          }
        }
      }
      float fg_ratio = (float)fg_c / (float)(mask_h * mask_w);
      float score = iou_slice[m];
      if (fg_ratio > 0.80f) score -= 5.0f;

      // Verify if prompt point is inside this candidate mask
      int pr = (int)(cand_py / 4.0f);
      int pc = (int)(cand_px / 4.0f);
      pr = std::max(0, std::min(mask_h - 1, pr));
      pc = std::max(0, std::min(mask_w - 1, pc));
      bool pt_in_mask = (mask_slice[offset + (size_t)pr * mask_w + pc] > 0.0f);
      if (!pt_in_mask) score -= 3.0f;

      // If mask is not empty, check compactness around prompt point
      if (fg_c > 0) {
        float cen_r = sum_r / (float)fg_c;
        float cen_c = sum_c / (float)fg_c;
        float dist_cen = std::sqrt((cen_r - (float)pr) * (cen_r - (float)pr) +
                                   (cen_c - (float)pc) * (cen_c - (float)pc));
        float r_approx = std::sqrt((float)fg_c / 3.14159f);
        if (r_approx > 4.0f && dist_cen > r_approx * 1.5f) {
          score -= 2.0f;
        }
      }

      // Only penalize massive full-screen multi-object agglomerations, never small valid objects!
      if (max_ex_area > 5.0f && fg_c > 0) {
        if (fg_c > max_ex_area * 2.5f) {
          float ratio = (float)fg_c / (max_ex_area * 2.5f);
          score -= (ratio - 1.0f) * 2.0f;
        }
      }

      if (p < num_exemplars) {
        score += 5.0f;
      }

      if (score > best_score) {
        best_score = score;
        best_idx = m;
      }
    }

    const size_t slice_offset = (size_t)best_idx * mask_h * mask_w;
    std::vector<uint8_t> bin_vec((size_t)mask_w * mask_h, 0);
    int min_r = mask_h, max_r = -1, min_c = mask_w, max_c = -1;
    int fg_total = 0;

    // Direct logit thresholding: logit > 0.0f <=> sigmoid(logit) > 0.5
    for (int r = 0; r < mask_h; ++r) {
      const size_t row_off = (size_t)r * mask_w;
      for (int c = 0; c < mask_w; ++c) {
        if (mask_slice[slice_offset + row_off + c] > 0.0f) {
          bin_vec[row_off + c] = 1;
          fg_total++;
          if (r < min_r) min_r = r;
          if (r > max_r) max_r = r;
          if (c < min_c) min_c = c;
          if (c > max_c) max_c = c;
        }
      }
    }

    int min_fg = (p < num_exemplars) ? 1 : std::max(2, std::min(10, (int)std::round(min_dist_1024 / 4.0f)));
    if (fg_total >= min_fg && fg_total <= (int)(mask_h * mask_w * 0.85f)) {
      raw_instances[p].x1 = (double)min_c / 256.0 * orig_w;
      raw_instances[p].y1 = (double)min_r / 256.0 * orig_h;
      raw_instances[p].x2 = (double)(max_c + 1) / 256.0 * orig_w;
      raw_instances[p].y2 = (double)(max_r + 1) / 256.0 * orig_h;
      raw_instances[p].sim_score = accepted_peaks[p].sim;
      raw_instances[p].iou_pred = best_score;
      raw_instances[p].bin_mask = std::move(bin_vec);
      raw_instances[p].min_c = min_c;
      raw_instances[p].max_c = max_c;
      raw_instances[p].min_r = min_r;
      raw_instances[p].max_r = max_r;
      raw_instances[p].fg_count = fg_total;
      raw_instances[p].valid = true;
    }
  };

  // Prompts per Run. Each prompt costs 3 x 256 x 256 floats of output (768 KB).
  //
  // Measured on an optimized build, 2448 x 2448 image yielding 176 peaks
  // (GTX 1650 / 12-thread CPU). Instances were identical at every batch size:
  //
  //            batch=1   batch=8   batch=16   batch=32   batch=64
  //   GPU       3.49s     2.76s      2.07s      1.92s      2.82s
  //
  // Batching pays off on the GPU because it amortizes submission latency, and falls
  // back again at 64 where this card runs short of VRAM; 32 is the default there. On
  // the CPU the decoder is small and the per-call overhead already low, so the
  // OpenMP fan-out over peaks (8.05s here) beats any batched variant, and that is the
  // path taken whenever the decoder session is on the CPU provider.
  int dec_batch = dec_on_gpu ? 32 : 1;
  {
    const char* ev = std::getenv("PLIMAN_SAM_DECODER_BATCH");
    if (ev != NULL) {
      long v = std::strtol(ev, NULL, 10);
      if (v >= 1 && v <= 256) dec_batch = (int)v;
    }
  }
  if (dec_batch > num_peaks) dec_batch = std::max(1, num_peaks);

  // CPU path: one prompt per Run, peaks fanned out across threads. Chosen whenever the
  // decoder is on the CPU provider and no explicit batch size was requested.
  const bool use_omp_peaks = (!dec_on_gpu && dec_batch == 1 && num_peaks > 1);

#if defined(_OPENMP)
  // num_threads(...) on the directive is sufficient. Calling omp_set_num_threads() here
  // used to change the *process-wide* default, so one PerSAM call with threads = 2
  // silently capped every other OpenMP region in the package for the rest of the
  // R session.
  const int peak_threads = (num_threads > 0) ? num_threads : omp_get_max_threads();
#else
  const int peak_threads = 1;
#endif

  if (use_omp_peaks) {
    #pragma omp parallel for num_threads(peak_threads) schedule(dynamic)
    for (int p = 0; p < num_peaks; ++p) {
      float pt_coords[2] = { accepted_peaks[p].px, accepted_peaks[p].py };
      float pt_label[1] = { 1.0f };
      int64_t pt_shape[3] = { 1, 1, 2 };
      int64_t lbl_shape[2] = { 1, 1 };

      OrtValue* t_pts = NULL;
      OrtValue* t_lbl = NULL;
      (void)ort->CreateTensorWithDataAsOrtValue(memory_info, pt_coords, 2 * sizeof(float),
        pt_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &t_pts);
      (void)ort->CreateTensorWithDataAsOrtValue(memory_info, pt_label, sizeof(float),
        lbl_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &t_lbl);

      const OrtValue* s_in[] = {
        enc_outputs[2], enc_outputs[0], enc_outputs[1],
        t_pts, t_lbl, mask_input_tensor, has_mask_tensor
      };
      OrtValue* s_out[2] = { NULL, NULL };
      OrtStatus* s_st = ort->Run(session_dec, run_options, dec_in_names, s_in, 7,
                                 dec_out_names, 2, s_out);

      if (s_st == NULL) {
        OrtTensorTypeAndShapeInfo* iou_info = NULL;
        (void)ort->GetTensorTypeAndShape(s_out[1], &iou_info);
        size_t iou_nd = 0;
        (void)ort->GetDimensionsCount(iou_info, &iou_nd);
        std::vector<int64_t> iou_dims(iou_nd);
        if (iou_nd > 0) (void)ort->GetDimensions(iou_info, iou_dims.data(), iou_nd);
        const int num_masks = (iou_nd >= 2 && iou_dims[1] > 0) ? (int)iou_dims[1] : 3;
        ort->ReleaseTensorTypeAndShapeInfo(iou_info);

        float* iou_data = NULL;
        float* mask_data = NULL;
        (void)ort->GetTensorMutableData(s_out[1], (void**)&iou_data);
        (void)ort->GetTensorMutableData(s_out[0], (void**)&mask_data);
        if (iou_data != NULL && mask_data != NULL) {
          process_prompt(p, mask_data, iou_data, num_masks,
                         accepted_peaks[p].px, accepted_peaks[p].py);
        }
        ort->ReleaseValue(s_out[0]);
        ort->ReleaseValue(s_out[1]);
      } else {
        ort->ReleaseStatus(s_st);
      }
      ort->ReleaseValue(t_pts);
      ort->ReleaseValue(t_lbl);
    }
  }

  std::vector<float> b_coords, b_labels, b_mask_in, b_has_mask;

  // GPU decoder with more than one batch: bind the image features once (IoBinding).
  std::unique_ptr<SamDecoderBinding> peak_binding;
  if (!use_omp_peaks && dec_on_gpu && num_peaks > dec_batch) {
    peak_binding.reset(new SamDecoderBinding(ort, session_dec, enc_outputs, memory_info));
    if (!peak_binding->ok()) peak_binding.reset();
  }

  for (int start_p = 0; !use_omp_peaks && start_p < num_peaks; start_p += dec_batch) {
    const int cur = std::min(dec_batch, num_peaks - start_p);

    b_coords.assign((size_t)cur * 2, 0.0f);
    b_labels.assign((size_t)cur, 1.0f);
    b_mask_in.assign((size_t)cur * 256 * 256, 0.0f);
    b_has_mask.assign((size_t)cur, 0.0f);
    for (int k = 0; k < cur; ++k) {
      b_coords[(size_t)k * 2 + 0] = accepted_peaks[start_p + k].px;
      b_coords[(size_t)k * 2 + 1] = accepted_peaks[start_p + k].py;
    }

    int64_t pts_shape[3] = { (int64_t)cur, 1, 2 };
    int64_t lbl_shape[2] = { (int64_t)cur, 1 };
    int64_t mi_shape[4]  = { (int64_t)cur, 1, 256, 256 };
    int64_t hm_shape[1]  = { (int64_t)cur };

    OrtValue* t_pts = NULL;
    OrtValue* t_lbl = NULL;
    OrtValue* t_mi = NULL;
    OrtValue* t_hm = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(memory_info, b_coords.data(),
      b_coords.size() * sizeof(float), pts_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &t_pts);
    (void)ort->CreateTensorWithDataAsOrtValue(memory_info, b_labels.data(),
      b_labels.size() * sizeof(float), lbl_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &t_lbl);
    (void)ort->CreateTensorWithDataAsOrtValue(memory_info, b_mask_in.data(),
      b_mask_in.size() * sizeof(float), mi_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &t_mi);
    (void)ort->CreateTensorWithDataAsOrtValue(memory_info, b_has_mask.data(),
      b_has_mask.size() * sizeof(float), hm_shape, 1, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &t_hm);

    const OrtValue* b_in[] = {
      enc_outputs[2], enc_outputs[0], enc_outputs[1], t_pts, t_lbl, t_mi, t_hm
    };
    OrtValue* b_out[2] = { NULL, NULL };
    OrtStatus* b_st = peak_binding
      ? peak_binding->run(run_options, t_pts, t_lbl, t_mi, t_hm, b_out)
      : ort->Run(session_dec, run_options, dec_in_names, b_in, 7, dec_out_names, 2, b_out);

    if (b_st == NULL) {
      OrtTensorTypeAndShapeInfo* iou_info = NULL;
      (void)ort->GetTensorTypeAndShape(b_out[1], &iou_info);
      size_t iou_nd = 0;
      (void)ort->GetDimensionsCount(iou_info, &iou_nd);
      std::vector<int64_t> iou_dims(iou_nd);
      if (iou_nd > 0) (void)ort->GetDimensions(iou_info, iou_dims.data(), iou_nd);
      const int num_masks = (iou_nd >= 2 && iou_dims[1] > 0) ? (int)iou_dims[1] : 3;
      ort->ReleaseTensorTypeAndShapeInfo(iou_info);

      float* iou_data = NULL;
      float* mask_data = NULL;
      (void)ort->GetTensorMutableData(b_out[1], (void**)&iou_data);
      (void)ort->GetTensorMutableData(b_out[0], (void**)&mask_data);

      if (iou_data != NULL && mask_data != NULL) {
        const size_t per_prompt = (size_t)num_masks * mask_h * mask_w;
        for (int k = 0; k < cur; ++k) {
          process_prompt(start_p + k,
                         mask_data + (size_t)k * per_prompt,
                         iou_data + (size_t)k * num_masks,
                         num_masks,
                         accepted_peaks[start_p + k].px,
                         accepted_peaks[start_p + k].py);
        }
      }
      ort->ReleaseValue(b_out[0]);
      ort->ReleaseValue(b_out[1]);
    } else {
      // A failed batch leaves its peaks invalid, exactly as a failed single Run did.
      ort->ReleaseStatus(b_st);
    }

    ort->ReleaseValue(t_pts);
    ort->ReleaseValue(t_lbl);
    ort->ReleaseValue(t_mi);
    ort->ReleaseValue(t_hm);
  }

  // Collect valid instances on main thread
  std::vector<PersamInst> instances;
  instances.reserve(num_peaks);
  for (int p = 0; p < num_peaks; ++p) {
    if (raw_instances[p].valid) {
      instances.push_back(std::move(raw_instances[p]));
    }
  }

  // 8. Accelerated Instance IoU NMS with AABB Bounding Box Filter
  std::vector<bool> suppressed(instances.size(), false);
  for (size_t i = 0; i < instances.size(); ++i) {
    if (suppressed[i]) continue;
    for (size_t j = i + 1; j < instances.size(); ++j) {
      if (suppressed[j]) continue;

      // Fast AABB rejection: if bounding boxes do not intersect, IoU is strictly 0!
      if (instances[i].x2 < instances[j].x1 || instances[i].x1 > instances[j].x2 ||
          instances[i].y2 < instances[j].y1 || instances[i].y1 > instances[j].y2) {
        continue;
      }

      // Fast bounded intersection check on overlapping subgrid
      int r_start = std::max(instances[i].min_r, instances[j].min_r);
      int r_end   = std::min(instances[i].max_r, instances[j].max_r);
      int c_start = std::max(instances[i].min_c, instances[j].min_c);
      int c_end   = std::min(instances[i].max_c, instances[j].max_c);

      int intersection = 0;
      if (r_start <= r_end && c_start <= c_end) {
        for (int r = r_start; r <= r_end; ++r) {
          size_t row_off = (size_t)r * 256;
          for (int c = c_start; c <= c_end; ++c) {
            if (instances[i].bin_mask[row_off + c] && instances[j].bin_mask[row_off + c]) {
              intersection++;
            }
          }
        }
      }

      int union_cnt = instances[i].fg_count + instances[j].fg_count - intersection;
      double iou = (union_cnt > 0) ? ((double)intersection / (double)union_cnt) : 0.0;
      int min_fg = std::min(instances[i].fg_count, instances[j].fg_count);
      double iom = (min_fg > 0) ? ((double)intersection / (double)min_fg) : 0.0;

      double bx1 = std::max(instances[i].x1, instances[j].x1);
      double by1 = std::max(instances[i].y1, instances[j].y1);
      double bx2 = std::min(instances[i].x2, instances[j].x2);
      double by2 = std::min(instances[i].y2, instances[j].y2);
      double b_inter = (bx2 > bx1 && by2 > by1) ? (bx2 - bx1) * (by2 - by1) : 0.0;
      double b_area_i = (instances[i].x2 - instances[i].x1) * (instances[i].y2 - instances[i].y1);
      double b_area_j = (instances[j].x2 - instances[j].x1) * (instances[j].y2 - instances[j].y1);
      double b_iou = (b_inter > 0) ? (b_inter / (b_area_i + b_area_j - b_inter)) : 0.0;
      double b_iom = (b_inter > 0) ? (b_inter / std::min(b_area_i, b_area_j)) : 0.0;

      // Centers for geometric containment verification:
      double cx_i = (instances[i].x1 + instances[i].x2) * 0.5;
      double cy_i = (instances[i].y1 + instances[i].y2) * 0.5;
      double cx_j = (instances[j].x1 + instances[j].x2) * 0.5;
      double cy_j = (instances[j].y1 + instances[j].y2) * 0.5;

      bool center_contained = (cx_i >= instances[j].x1 && cx_i <= instances[j].x2 &&
                               cy_i >= instances[j].y1 && cy_i <= instances[j].y2) ||
                              (cx_j >= instances[i].x1 && cx_j <= instances[i].x2 &&
                               cy_j >= instances[i].y1 && cy_j <= instances[i].y2);

      // CRITICAL FIX: Two circular/compact objects (like logs or seeds) packed tightly
      // often have high bounding box overlap (b_iou or b_iom) at corners or curvatures,
      // but their pixel masks are completely disjoint (mask IoU ~ 0).
      // We must NEVER suppress an instance based on bounding box overlap if their masks do not overlap!
      bool should_suppress = false;
      if (iou > iou_threshold || iom > 0.60) {
        should_suppress = true;
      } else if (iou > 0.20 && (b_iou > 0.80 || (b_iom > 0.85 && center_contained))) {
        should_suppress = true;
      }

      if (should_suppress) {
        if (instances[i].sim_score >= instances[j].sim_score) {
          suppressed[j] = true;
        } else {
          suppressed[i] = true;
          break;
        }
      }
    }
  }

  std::vector<PersamInst> kept_instances;
  for (size_t i = 0; i < instances.size(); ++i) {
    if (!suppressed[i]) kept_instances.push_back(std::move(instances[i]));
  }

  // 9. Prepare Return Structures and Direct combined_labels Projection
  int num_final = (int)kept_instances.size();
  Rcpp::NumericMatrix res_boxes(num_final, 4);
  Rcpp::NumericVector res_scores(num_final);
  Rcpp::IntegerMatrix combined_labels((int)orig_w, (int)orig_h);

  // Project the 256x256 instance masks onto the full-resolution label matrix. The
  // row/column index of the mask depends only on y (resp. x), so both are precomputed
  // once instead of running a double division and std::round per pixel: on a 24 MP
  // image with many instances that inner expression was the whole cost of this stage.
  {
    const int ow_i = (int)orig_w;
    const int oh_i = (int)orig_h;
    std::vector<int> col_lut((size_t)std::max(0, ow_i));
    std::vector<int> row_lut((size_t)std::max(0, oh_i));
    for (int x = 0; x < ow_i; ++x) {
      col_lut[x] = std::min(255, std::max(0, (int)std::round((x + 0.5) / orig_w * 256.0 - 0.5)));
    }
    for (int y = 0; y < oh_i; ++y) {
      row_lut[y] = std::min(255, std::max(0, (int)std::round((y + 0.5) / orig_h * 256.0 - 0.5)));
    }
    int* lbl_ptr = INTEGER(combined_labels);

    for (int i = 0; i < num_final; ++i) {
      res_boxes(i, 0) = kept_instances[i].x1;
      res_boxes(i, 1) = kept_instances[i].y1;
      res_boxes(i, 2) = kept_instances[i].x2;
      res_boxes(i, 3) = kept_instances[i].y2;
      res_scores[i]   = kept_instances[i].sim_score;

      const int inst_id = i + 1;
      const PersamInst& inst = kept_instances[i];
      int bx1 = std::max(0, (int)std::floor(inst.x1));
      int by1 = std::max(0, (int)std::floor(inst.y1));
      int bx2 = std::min(ow_i - 1, (int)std::ceil(inst.x2));
      int by2 = std::min(oh_i - 1, (int)std::ceil(inst.y2));
      if (bx1 > bx2 || by1 > by2) continue;

      const uint8_t* bm = inst.bin_mask.data();
      for (int y = by1; y <= by2; ++y) {
        const size_t row_off = (size_t)row_lut[y] * 256;
        // combined_labels is [width, height] column-major, so column y is contiguous.
        int* col = lbl_ptr + (size_t)y * ow_i;
        for (int x = bx1; x <= bx2; ++x) {
          if (bm[row_off + col_lut[x]] && col[x] == 0) col[x] = inst_id;
        }
      }
    }
  }

  // Cleanup
  ort->ReleaseRunOptions(run_options);
  if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
  ort->ReleaseValue(mask_input_tensor);
  ort->ReleaseValue(has_mask_tensor);
  for (int i = 0; i < 3; ++i) ort->ReleaseValue(enc_outputs[i]);

  // The whole bank (not only the active set) is returned, so that the memory carried to
  // the next image keeps every prototype learned so far.
  Rcpp::List ret_protos;
  Rcpp::List sem_ret(bank_sem.size());
  for (size_t i = 0; i < bank_sem.size(); ++i) {
    sem_ret[i] = Rcpp::wrap(bank_sem[i]);
  }
  Rcpp::List hr0_ret(bank_hr0.size());
  for (size_t i = 0; i < bank_hr0.size(); ++i) {
    hr0_ret[i] = Rcpp::wrap(bank_hr0[i]);
  }
  // Serialize the dense ZNCC kernels so that feat_res = 1024 keeps working when these
  // prototypes are carried to the next image (previously the kernels were discarded and
  // the dense path silently returned an empty similarity map).
  Rcpp::List dense_ret(bank_dense.size());
  for (size_t i = 0; i < bank_dense.size(); ++i) {
    const DenseExemplarKernel& dk = bank_dense[i];
    const int n_ent = (int)dk.entries.size();
    Rcpp::IntegerVector dxv(n_ent), dyv(n_ent);
    Rcpp::NumericVector wv(n_ent);
    Rcpp::NumericMatrix tz(n_ent, 3);
    for (int k = 0; k < n_ent; ++k) {
      dxv[k] = dk.entries[k].dx;
      dyv[k] = dk.entries[k].dy;
      wv[k]  = dk.entries[k].w;
      tz(k, 0) = dk.entries[k].t_zero[0];
      tz(k, 1) = dk.entries[k].t_zero[1];
      tz(k, 2) = dk.entries[k].t_zero[2];
    }
    dense_ret[i] = Rcpp::List::create(
      Rcpp::Named("dx") = dxv,
      Rcpp::Named("dy") = dyv,
      Rcpp::Named("w") = wv,
      Rcpp::Named("t_zero") = tz,
      Rcpp::Named("radius") = dk.radius,
      Rcpp::Named("sum_w") = dk.sum_w,
      Rcpp::Named("tmpl_std") = dk.tmpl_std
    );
  }
  // Negative bank (this image's negatives first, then the carried ones), compacted in R
  // to max_prototypes like the positives.
  Rcpp::List neg_ret(bank_neg.size());
  for (size_t i = 0; i < bank_neg.size(); ++i) {
    neg_ret[i] = Rcpp::wrap(bank_neg[i]);
  }
  ret_protos = Rcpp::List::create(
    Rcpp::Named("semantic") = sem_ret,
    Rcpp::Named("hr0") = hr0_ret,
    Rcpp::Named("dense") = dense_ret,
    Rcpp::Named("negative") = neg_ret,
    Rcpp::Named("avg_area") = avg_ex_area,
    Rcpp::Named("min_area") = min_ex_area,
    Rcpp::Named("max_area") = max_ex_area
  );

  return Rcpp::List::create(
    Rcpp::Named("boxes") = res_boxes,
    Rcpp::Named("scores") = res_scores,
    Rcpp::Named("labels") = combined_labels,
    Rcpp::Named("masks") = Rcpp::List(),
    Rcpp::Named("similarity_map") = sim_mat,
    Rcpp::Named("prototypes") = ret_protos,
    Rcpp::Named("active_prototypes") = Rcpp::IntegerVector(active_idx.begin(), active_idx.end()) + 1
  );
}

// ============================================================================
// SAM 3 (Segment Anything with Concepts, Meta, SAM License)
// ============================================================================
// Three ONNX graphs, the split used by the usls exporter "v2" and by
// inst/python/export_sam3_onnx.py:
//   vision encoder  images [1, 3, H, W] (stretched to H x W, (x/255 - 0.5)/0.5)
//                   -> fpn_feat_0, fpn_feat_1, fpn_feat_2, fpn_pos_2
//   text encoder    input_ids, attention_mask [1, 32] (CLIP BPE, padded with 49407)
//                   -> text_features [1, 32, 256], text_mask [1, 32]
//   decoder         the four FPN maps, text_features, text_mask,
//                   input_boxes [1, N, 4] (cx, cy, w, h normalized), input_boxes_labels
//                   [1, N] (1 positive, 0 negative exemplar; one box labelled -10 when
//                   there is none) -> pred_masks [1, Q, h, w] (logits), pred_boxes
//                   [1, Q, 4] (x1, y1, x2, y2 normalized), pred_logits [1, Q],
//                   presence_logits [1, 1]
// Inputs and outputs are matched by name (falling back to position) and converted to
// whatever element type each graph declares, so fp32 exports, fp16 exports with float32
// I/O and fully fp16 exports all run unchanged.

static int sam3_name_index(const std::vector<std::string>& names, const char* want, int fallback) {
  for (size_t i = 0; i < names.size(); ++i) if (names[i] == want) return (int)i;
  return (fallback >= 0 && fallback < (int)names.size()) ? fallback : -1;
}

// Copies an output tensor into float32, whatever its element type.
static bool sam3_value_to_float(const OrtApi* ort, OrtValue* v, std::vector<float>& out,
                                std::vector<int64_t>& dims) {
  if (v == NULL) return false;
  OrtTensorTypeAndShapeInfo* si = NULL;
  OrtStatus* st = ort->GetTensorTypeAndShape(v, &si);
  if (st != NULL) { ort->ReleaseStatus(st); return false; }
  ONNXTensorElementDataType et = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  size_t nd = 0, cnt = 0;
  // Every status is released (a non-NULL status is an allocation) and any failure
  // makes the read fail.
  auto ok = [&](OrtStatus* s) -> bool {
    if (s == NULL) return true;
    ort->ReleaseStatus(s);
    return false;
  };
  bool good = ok(ort->GetTensorElementType(si, &et)) && ok(ort->GetDimensionsCount(si, &nd));
  dims.assign(nd, 0);
  if (good && nd > 0) good = ok(ort->GetDimensions(si, dims.data(), nd));
  if (good) good = ok(ort->GetTensorShapeElementCount(si, &cnt));
  ort->ReleaseTensorTypeAndShapeInfo(si);
  void* p = NULL;
  if (good) good = ok(ort->GetTensorMutableData(v, &p));
  if (!good) return false;
  out.resize(cnt);
  if (p == NULL || cnt == 0) return cnt == 0;
  switch (et) {
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT:
      std::memcpy(out.data(), p, cnt * sizeof(float));
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16:
      for (size_t i = 0; i < cnt; ++i) out[i] = half_to_float(((const uint16_t*)p)[i]);
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_DOUBLE:
      for (size_t i = 0; i < cnt; ++i) out[i] = (float)((const double*)p)[i];
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64:
      for (size_t i = 0; i < cnt; ++i) out[i] = (float)((const int64_t*)p)[i];
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32:
      for (size_t i = 0; i < cnt; ++i) out[i] = (float)((const int32_t*)p)[i];
      break;
    default:  // bool / uint8
      for (size_t i = 0; i < cnt; ++i) out[i] = (float)((const uint8_t*)p)[i];
      break;
  }
  return true;
}

// Owns the buffer behind one input tensor, in the element type the graph declares.
struct Sam3Input {
  std::vector<float> f32;
  std::vector<uint16_t> f16;
  std::vector<int64_t> i64;
  std::vector<int32_t> i32;
  std::vector<uint8_t> u8;
  std::vector<double> f64;
  OrtValue* value = NULL;
};

// Float data -> tensor of type `want`. When the graph takes float32 the caller's buffer
// is wrapped without a copy (it must outlive the Run call).
static bool sam3_float_input(const OrtApi* ort, OrtMemoryInfo* mem, ONNXTensorElementDataType want,
                             const float* data, size_t n, const std::vector<int64_t>& dims,
                             Sam3Input& in, std::string* err) {
  OrtStatus* st = NULL;
  if (want == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    in.f16.resize(n);
    for (size_t i = 0; i < n; ++i) in.f16[i] = float_to_half(data[i]);
    st = ort->CreateTensorWithDataAsOrtValue(mem, in.f16.data(), n * sizeof(uint16_t), dims.data(), dims.size(),
                                             ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &in.value);
  } else if (want == ONNX_TENSOR_ELEMENT_DATA_TYPE_DOUBLE) {
    in.f64.assign(data, data + n);
    st = ort->CreateTensorWithDataAsOrtValue(mem, in.f64.data(), n * sizeof(double), dims.data(), dims.size(),
                                             ONNX_TENSOR_ELEMENT_DATA_TYPE_DOUBLE, &in.value);
  } else {
    st = ort->CreateTensorWithDataAsOrtValue(mem, (void*)data, n * sizeof(float), dims.data(), dims.size(),
                                             ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in.value);
  }
  if (st != NULL) {
    if (err) *err = ort->GetErrorMessage(st);
    ort->ReleaseStatus(st);
    return false;
  }
  return true;
}

// Integer data (token ids, masks, box labels) -> tensor of type `want`.
static bool sam3_int_input(const OrtApi* ort, OrtMemoryInfo* mem, ONNXTensorElementDataType want,
                           const std::vector<int64_t>& data, const std::vector<int64_t>& dims,
                           Sam3Input& in, std::string* err) {
  const size_t n = data.size();
  OrtStatus* st = NULL;
  switch (want) {
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_BOOL:
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_UINT8:
      in.u8.resize(n);
      for (size_t i = 0; i < n; ++i) in.u8[i] = (uint8_t)(data[i] != 0 ? 1 : 0);
      st = ort->CreateTensorWithDataAsOrtValue(mem, in.u8.data(), n, dims.data(), dims.size(), want, &in.value);
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32:
      in.i32.resize(n);
      for (size_t i = 0; i < n; ++i) in.i32[i] = (int32_t)data[i];
      st = ort->CreateTensorWithDataAsOrtValue(mem, in.i32.data(), n * sizeof(int32_t), dims.data(), dims.size(),
                                               want, &in.value);
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT:
      in.f32.resize(n);
      for (size_t i = 0; i < n; ++i) in.f32[i] = (float)data[i];
      st = ort->CreateTensorWithDataAsOrtValue(mem, in.f32.data(), n * sizeof(float), dims.data(), dims.size(),
                                               want, &in.value);
      break;
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16:
      in.f16.resize(n);
      for (size_t i = 0; i < n; ++i) in.f16[i] = float_to_half((float)data[i]);
      st = ort->CreateTensorWithDataAsOrtValue(mem, in.f16.data(), n * sizeof(uint16_t), dims.data(), dims.size(),
                                               want, &in.value);
      break;
    default:
      in.i64 = data;
      st = ort->CreateTensorWithDataAsOrtValue(mem, in.i64.data(), n * sizeof(int64_t), dims.data(), dims.size(),
                                               ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &in.value);
      break;
  }
  if (st != NULL) {
    if (err) *err = ort->GetErrorMessage(st);
    ort->ReleaseStatus(st);
    return false;
  }
  return true;
}

static void sam3_release_values(const OrtApi* ort, std::vector<OrtValue*>& vals) {
  for (size_t i = 0; i < vals.size(); ++i) if (vals[i]) { ort->ReleaseValue(vals[i]); vals[i] = NULL; }
}

static inline float sam3_sigmoid(float x) { return 1.0f / (1.0f + std::exp(-x)); }

// A GPU reset or exhausted VRAM can make a run "succeed" with an output that was never
// written: constant (all zeros) or non-finite. Real SAM 3 outputs are never constant.
static bool sam3_degenerate(const std::vector<float>& v) {
  if (v.empty()) return true;
  bool constant = true;
  for (size_t i = 0; i < v.size(); ++i) {
    if (!std::isfinite(v[i])) return true;
    if (v[i] != v[0]) constant = false;
  }
  return constant;
}

static bool sam3_on_gpu(const CachedSession& cs) { return cs.meta != NULL && cs.meta->is_gpu; }

static void sam3_stop_degenerate(const CachedSession& cs, const char* stage) {
  Rcpp::stop(std::string("SAM 3 ") + stage + ": empty output on the GPU (" +
             cs.meta->provider + "; device reset or GPU memory exhausted).");
}

// Run() that returns the memory arena to the system afterwards. The attention layers of
// the vision encoder need GBs for a moment; on CUDA the arena would otherwise keep them,
// and on a 4 GB card the next image pages to system memory (fp32 on a GTX 1650: 11 s for
// the first image, 55 s for the next ones). DirectML has no such arena and rejects the
// option. A run refused because of the option is repeated without it.
static OrtStatus* sam3_run_shrink(const OrtApi* ort, const CachedSession& cs,
                                  const std::vector<const char*>& in_n,
                                  const std::vector<OrtValue*>& ins,
                                  const std::vector<const char*>& out_n,
                                  std::vector<OrtValue*>& outs) {
  std::string arena;
  if (!sam3_on_gpu(cs)) {
    arena = "cpu:0";
  } else if (cs.meta->provider == "cuda") {
    arena = "gpu:" + std::to_string(std::max(0, cs.meta->device_id));
  }
  OrtRunOptions* ro = NULL;
  if (!arena.empty()) {
    OrtStatus* s0 = ort->CreateRunOptions(&ro);
    if (s0 != NULL) { ort->ReleaseStatus(s0); ro = NULL; }
    if (ro != NULL) {
      s0 = ort->AddRunConfigEntry(ro, "memory.enable_memory_arena_shrinkage", arena.c_str());
      if (s0 != NULL) ort->ReleaseStatus(s0);
    }
  }
  OrtStatus* st = ort->Run(cs.session, ro, in_n.data(), (const OrtValue* const*)ins.data(), ins.size(),
                           out_n.data(), out_n.size(), outs.data());
  if (st != NULL && ro != NULL &&
      std::string(ort->GetErrorMessage(st)).find("arena based") != std::string::npos) {
    ort->ReleaseStatus(st);
    sam3_release_values(ort, outs);
    st = ort->Run(cs.session, NULL, in_n.data(), (const OrtValue* const*)ins.data(), ins.size(),
                  out_n.data(), out_n.size(), outs.data());
  }
  if (ro != NULL) ort->ReleaseRunOptions(ro);
  return st;
}

// Evicts cached GPU ONNX sessions matching `model_path` without disturbing the
// SAM 3 feature caches (`g_sam3_vision_cache` / `g_sam3_text_cache`).
static void sam3_evict_path_sessions(const OrtApi* ort, const std::string& model_path) {
  if (ort == NULL || model_path.empty()) return;
  const std::string prefix = model_path + "_th_";
  std::vector<std::string> victims;
  for (std::map<std::string, CachedSession>::const_iterator it = g_session_cache.begin();
       it != g_session_cache.end(); ++it) {
    if (it->first.rfind(prefix, 0) != 0) continue;
    auto mit = g_session_meta.find(it->first);
    if (mit != g_session_meta.end() && mit->second && mit->second->is_gpu) {
      victims.push_back(it->first);
    }
  }
  for (size_t i = 0; i < victims.size(); ++i) {
    evict_cached_session_by_key(ort, victims[i]);
  }
}

// A free slot of the SAM 3 vision cache, or the least recently used one when the cache
// holds PLIMAN_SAM3_CACHE entries (default 2).
static Sam3VisionFeatures* sam3_vision_slot() {
  size_t cap = 2;
  const char* ev = std::getenv("PLIMAN_SAM3_CACHE");
  if (ev != NULL) {
    long v = std::strtol(ev, NULL, 10);
    if (v >= 1 && v <= 16) cap = (size_t)v;
  }
  Sam3VisionFeatures* slot = NULL;
  for (size_t i = 0; i < g_sam3_vision_cache.size() && slot == NULL; ++i)
    if (!g_sam3_vision_cache[i].valid) slot = &g_sam3_vision_cache[i];
  if (slot == NULL && g_sam3_vision_cache.size() < cap) {
    g_sam3_vision_cache.push_back(Sam3VisionFeatures());
    slot = &g_sam3_vision_cache.back();
  }
  if (slot == NULL) {
    slot = &g_sam3_vision_cache[0];
    for (size_t i = 1; i < g_sam3_vision_cache.size(); ++i)
      if (g_sam3_vision_cache[i].last_used < slot->last_used) slot = &g_sam3_vision_cache[i];
  }
  return slot;
}

// Runs SAM 3's vision encoder (or reuses cached features for the same tensor and path).
// Stores the 4 concept FPN outputs plus, when present in the graph, the 3 tracker
// outputs (`embedding`, `high0`, `high1`) used by run_sam3_click_cpp().
static Sam3VisionFeatures* sam3_get_vision_features(const OrtApi* ort,
                                                    Rcpp::NumericVector tensor_vec,
                                                    int img_h,
                                                    int img_w,
                                                    const std::string& vision_path,
                                                    int num_threads,
                                                    bool use_gpu,
                                                    int device_id,
                                                    bool* out_cached,
                                                    double* out_sec,
                                                    bool low_vram = false,
                                                    const std::vector<std::string>* evict_before = NULL) {
  std::string err;
  const size_t n_img = (size_t)3 * (size_t)img_h * (size_t)img_w;
  std::vector<float> img_values;
  sexp_to_float(tensor_vec, img_values, n_img);
  if (img_values.size() != n_img) Rcpp::stop("SAM 3: the image tensor does not match 3 x %d x %d.", img_h, img_w);
  const uint64_t img_hash = hash_bytes64(img_values.data(), n_img * sizeof(float));

  for (size_t i = 0; i < g_sam3_vision_cache.size(); ++i) {
    Sam3VisionFeatures& e = g_sam3_vision_cache[i];
    if (e.valid && e.tensor_hash == img_hash && e.tensor_size == n_img && e.path == vision_path) {
      e.last_used = ++g_sam3_tick;
      if (out_cached) *out_cached = true;
      if (out_sec) *out_sec = 0.0;
      return &e;
    }
  }
  if (out_cached) *out_cached = false;

  if (use_gpu && low_vram && evict_before != NULL) {
    for (size_t i = 0; i < evict_before->size(); ++i) {
      sam3_evict_path_sessions(ort, (*evict_before)[i]);
    }
  }

  auto t0 = std::chrono::steady_clock::now();
  CachedSession cs = get_or_create_cached_session(ort, vision_path, num_threads, use_gpu, device_id);
  std::vector<std::string> in_s, out_s;
  std::vector<const char*> in_n, out_n;
  get_session_io_names(ort, cs.session, in_s, in_n, out_s, out_n);
  if (in_n.empty() || out_n.size() < 4) Rcpp::stop("SAM 3 vision encoder: expected 1 input and at least 4 outputs.");
  Sam3Input img_in;
  const std::vector<int64_t> img_dims = { 1, 3, (int64_t)img_h, (int64_t)img_w };
  if (!sam3_float_input(ort, cs.mem_info, session_input_type(ort, cs.session, 0),
                        img_values.data(), n_img, img_dims, img_in, &err)) {
    Rcpp::stop("SAM 3 vision encoder input: " + err);
  }
  std::vector<OrtValue*> outs(out_n.size(), NULL);
  const std::vector<OrtValue*> vis_ins(1, img_in.value);
  const bool vis_on_gpu = sam3_on_gpu(cs);
  OrtStatus* st = sam3_run_shrink(ort, cs, in_n, vis_ins, out_n, outs);
  ort->ReleaseValue(img_in.value);
  if (st != NULL) {
    std::string msg = ort->GetErrorMessage(st);
    ort->ReleaseStatus(st);
    sam3_release_values(ort, outs);
    Rcpp::stop("SAM 3 vision encoder failed: " + msg);
  }

  Sam3VisionFeatures* slot = sam3_vision_slot();

  static const char* want_names[4] = { "fpn_feat_0", "fpn_feat_1", "fpn_feat_2", "fpn_pos_2" };
  bool ok = true;
  for (int k = 0; k < 4 && ok; ++k) {
    const int idx = sam3_name_index(out_s, want_names[k], k);
    ok = (idx >= 0) && sam3_value_to_float(ort, outs[idx], slot->feat[k], slot->dims[k]);
  }

  slot->has_tracker = false;
  for (int k = 0; k < 3; ++k) { slot->tracker_feat[k].clear(); slot->tracker_dims[k].clear(); }
  if (ok) {
    static const char* trk_names[3] = { "embedding", "high0", "high1" };
    int trk_idx[3];
    bool all_trk = true;
    for (int k = 0; k < 3; ++k) {
      trk_idx[k] = sam3_name_index(out_s, trk_names[k], -1);
      if (trk_idx[k] < 0) all_trk = false;
    }
    if (all_trk) {
      bool trk_ok = true;
      for (int k = 0; k < 3 && trk_ok; ++k) {
        trk_ok = sam3_value_to_float(ort, outs[trk_idx[k]], slot->tracker_feat[k], slot->tracker_dims[k]);
      }
      slot->has_tracker = trk_ok;
      if (!trk_ok) {
        for (int k = 0; k < 3; ++k) { slot->tracker_feat[k].clear(); slot->tracker_dims[k].clear(); }
      }
    }
  }

  sam3_release_values(ort, outs);
  // never cached: the next call would silently find no object (checked before the session,
  // and its metadata, may be released below)
  if (ok && vis_on_gpu) {
    for (int k = 0; k < 3; ++k) {
      if (sam3_degenerate(slot->feat[k])) {
        slot->valid = false;
        sam3_stop_degenerate(cs, "vision encoder");
      }
    }
  }
  if (use_gpu && low_vram) {
    // Release the vision GPU session once features are copied to RAM so decoder (~1.15 GB)
    // never shares limited VRAM with the vision encoder.
    sam3_evict_path_sessions(ort, vision_path);
  }
  if (!ok) {
    slot->valid = false;
    Rcpp::stop("SAM 3 vision encoder: could not read the FPN outputs.");
  }
  slot->tensor_hash = img_hash;
  slot->tensor_size = n_img;
  slot->path = vision_path;
  slot->last_used = ++g_sam3_tick;
  slot->valid = true;
  if (out_sec) *out_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return slot;
}

// ---- SAM 3 vision features on disk (prefetch worker) ---------------------------------
// A background R process runs the vision encoder for the next images and writes the
// features with sam3_vision_save_cpp(); the interactive session reads them into its own
// cache with sam3_vision_load_cpp(), so run_sam3_cpp() / run_sam3_click_cpp() find them
// (same tensor hash and encoder path) and never create the vision session. Format:
// "PS3V", uint32 version, uint64 tensor hash, uint64 tensor size, uint8 has_tracker, then
// 4 (or 7) arrays as uint32 ndims, int64 dims, uint64 n, float32 data.
static const char kSam3FeatMagic[4] = { 'P', 'S', '3', 'V' };

static bool sam3_write_array(FILE* f, const std::vector<float>& v, const std::vector<int64_t>& d) {
  const uint32_t nd = (uint32_t)d.size();
  const uint64_t n = (uint64_t)v.size();
  if (std::fwrite(&nd, sizeof(nd), 1, f) != 1) return false;
  if (nd > 0 && std::fwrite(d.data(), sizeof(int64_t), nd, f) != nd) return false;
  if (std::fwrite(&n, sizeof(n), 1, f) != 1) return false;
  if (n > 0 && std::fwrite(v.data(), sizeof(float), (size_t)n, f) != (size_t)n) return false;
  return true;
}

static bool sam3_read_array(FILE* f, std::vector<float>& v, std::vector<int64_t>& d) {
  uint32_t nd = 0;
  uint64_t n = 0;
  if (std::fread(&nd, sizeof(nd), 1, f) != 1 || nd > 8) return false;
  d.resize(nd);
  if (nd > 0 && std::fread(d.data(), sizeof(int64_t), nd, f) != nd) return false;
  if (std::fread(&n, sizeof(n), 1, f) != 1) return false;
  uint64_t prod = 1;
  for (uint32_t k = 0; k < nd; ++k) prod *= (uint64_t)std::max<int64_t>(d[k], 0);
  if (prod != n || n > ((uint64_t)1 << 32)) return false;
  v.resize((size_t)n);
  if (n > 0 && std::fread(v.data(), sizeof(float), (size_t)n, f) != (size_t)n) return false;
  return true;
}

// Runs (or reuses) the vision encoder for `tensor_vec` and writes its features to `file`.
// [[Rcpp::export]]
Rcpp::List sam3_vision_save_cpp(Rcpp::NumericVector tensor_vec,
                                int img_h,
                                int img_w,
                                std::string vision_path,
                                std::string lib_path,
                                std::string file,
                                int num_threads = 0,
                                bool use_gpu = false,
                                int device_id = -1) {
  const OrtApi* ort = get_ort_api(lib_path);
  bool cached = false;
  double sec = 0.0;
  Sam3VisionFeatures* vis = sam3_get_vision_features(
    ort, tensor_vec, img_h, img_w, vision_path, num_threads, use_gpu, device_id, &cached, &sec
  );
  FILE* f = std::fopen(file.c_str(), "wb");
  if (f == NULL) Rcpp::stop("SAM 3: cannot write the vision features to '" + file + "'.");
  const uint32_t version = 1;
  const uint64_t h = vis->tensor_hash, n = (uint64_t)vis->tensor_size;
  const uint8_t trk = vis->has_tracker ? 1 : 0;
  bool ok = std::fwrite(kSam3FeatMagic, 1, 4, f) == 4 &&
            std::fwrite(&version, sizeof(version), 1, f) == 1 &&
            std::fwrite(&h, sizeof(h), 1, f) == 1 &&
            std::fwrite(&n, sizeof(n), 1, f) == 1 &&
            std::fwrite(&trk, sizeof(trk), 1, f) == 1;
  for (int k = 0; k < 4 && ok; ++k) ok = sam3_write_array(f, vis->feat[k], vis->dims[k]);
  for (int k = 0; k < 3 && ok && trk; ++k) ok = sam3_write_array(f, vis->tracker_feat[k], vis->tracker_dims[k]);
  ok = (std::fclose(f) == 0) && ok;
  if (!ok) {
    std::remove(file.c_str());
    Rcpp::stop("SAM 3: writing the vision features to '" + file + "' failed (disk full?).");
  }
  char hex[17];
  std::snprintf(hex, sizeof(hex), "%016llx", (unsigned long long)h);
  return Rcpp::List::create(Rcpp::Named("hash") = std::string(hex),
                            Rcpp::Named("cached") = cached,
                            Rcpp::Named("vision_sec") = sec,
                            Rcpp::Named("tracker") = (bool)trk);
}

// Reads features written by sam3_vision_save_cpp() into the vision cache, keyed by
// `vision_path` (the encoder path the caller will pass to run_sam3_cpp()).
// [[Rcpp::export]]
bool sam3_vision_load_cpp(std::string file, std::string vision_path) {
  FILE* f = std::fopen(file.c_str(), "rb");
  if (f == NULL) return false;
  char magic[4];
  uint32_t version = 0;
  uint64_t h = 0, n = 0;
  uint8_t trk = 0;
  Sam3VisionFeatures tmp;
  bool ok = std::fread(magic, 1, 4, f) == 4 && std::memcmp(magic, kSam3FeatMagic, 4) == 0 &&
            std::fread(&version, sizeof(version), 1, f) == 1 && version == 1 &&
            std::fread(&h, sizeof(h), 1, f) == 1 &&
            std::fread(&n, sizeof(n), 1, f) == 1 &&
            std::fread(&trk, sizeof(trk), 1, f) == 1;
  for (int k = 0; k < 4 && ok; ++k) ok = sam3_read_array(f, tmp.feat[k], tmp.dims[k]);
  for (int k = 0; k < 3 && ok && trk; ++k) ok = sam3_read_array(f, tmp.tracker_feat[k], tmp.tracker_dims[k]);
  std::fclose(f);
  if (!ok) return false;
  for (size_t i = 0; i < g_sam3_vision_cache.size(); ++i) {
    Sam3VisionFeatures& e = g_sam3_vision_cache[i];
    if (e.valid && e.tensor_hash == h && e.tensor_size == (size_t)n && e.path == vision_path) {
      e.last_used = ++g_sam3_tick;
      return true;
    }
  }
  Sam3VisionFeatures* slot = sam3_vision_slot();
  for (int k = 0; k < 4; ++k) { slot->feat[k].swap(tmp.feat[k]); slot->dims[k].swap(tmp.dims[k]); }
  for (int k = 0; k < 3; ++k) {
    slot->tracker_feat[k].swap(tmp.tracker_feat[k]);
    slot->tracker_dims[k].swap(tmp.tracker_dims[k]);
  }
  slot->has_tracker = trk != 0;
  slot->tensor_hash = h;
  slot->tensor_size = (size_t)n;
  slot->path = vision_path;
  slot->last_used = ++g_sam3_tick;
  slot->valid = true;
  return true;
}

// TRUE when the vision features of `tensor_vec` for `vision_path` are in the cache.
// [[Rcpp::export]]
bool sam3_vision_cached_cpp(Rcpp::NumericVector tensor_vec, int img_h, int img_w,
                            std::string vision_path) {
  const size_t n_img = (size_t)3 * (size_t)img_h * (size_t)img_w;
  std::vector<float> img_values;
  sexp_to_float(tensor_vec, img_values, n_img);
  if (img_values.size() != n_img) return false;
  const uint64_t h = hash_bytes64(img_values.data(), n_img * sizeof(float));
  for (size_t i = 0; i < g_sam3_vision_cache.size(); ++i) {
    const Sam3VisionFeatures& e = g_sam3_vision_cache[i];
    if (e.valid && e.tensor_hash == h && e.tensor_size == n_img && e.path == vision_path) return true;
  }
  return false;
}

// Text prompt and exemplar boxes -> instances. `boxes` are exemplars in original image
// pixels (x1, y1, x2, y2) with `box_labels` 1 (positive) or 0 (negative); with no box the
// decoder gets the "no geometry" placeholder. Returns the kept detections sorted by
// score: boxes (pixels), scores, and, with `return_masks`, one probability map per
// instance (sigmoid of the mask logits) as a w x h matrix indexed (x, y), the
// convention of the other SAM runners (resampled per box in R).
// [[Rcpp::export]]
Rcpp::List run_sam3_cpp(Rcpp::NumericVector tensor_vec,
                        int img_h,
                        int img_w,
                        double orig_w,
                        double orig_h,
                        std::string vision_path,
                        std::string text_path,
                        std::string decoder_path,
                        std::string lib_path,
                        Rcpp::IntegerVector input_ids,
                        Rcpp::IntegerVector attention_mask,
                        Rcpp::NumericMatrix boxes,
                        Rcpp::IntegerVector box_labels,
                        double conf_threshold = 0.5,
                        double iou_threshold = 0.7,
                        int max_objects = 0,
                        bool return_masks = true,
                        int num_threads = 0,
                        bool use_gpu = false,
                        int device_id = -1,
                        bool text_use_gpu = true,
                        bool low_vram = false) {
  const OrtApi* ort = get_ort_api(lib_path);
  std::string err;

  // ---- 1. Vision features (cached by image tensor + encoder path) -------------------
  bool vision_cached = false;
  double vision_sec = 0.0, text_sec = 0.0, decoder_sec = 0.0;
  std::vector<std::string> evict_paths;
  if (use_gpu && low_vram) {
    evict_paths.push_back(decoder_path);
    evict_paths.push_back(text_path);
  }
  Sam3VisionFeatures* vis = sam3_get_vision_features(
    ort, tensor_vec, img_h, img_w, vision_path, num_threads, use_gpu, device_id,
    &vision_cached, &vision_sec, low_vram, &evict_paths
  );

  // ---- 2. Text features (cached by text encoder + token ids) -------------------------
  const int L = (int)input_ids.size();
  if (L < 1 || attention_mask.size() != L) Rcpp::stop("SAM 3: input_ids and attention_mask must have the same length.");
  std::string tkey = text_path + "|";
  for (int i = 0; i < L; ++i) { tkey += std::to_string(input_ids[i]); tkey += (attention_mask[i] ? "+" : "-"); }
  Sam3TextFeatures* txt = NULL;
  auto it_txt = g_sam3_text_cache.find(tkey);
  if (it_txt != g_sam3_text_cache.end()) {
    txt = &it_txt->second;
    txt->last_used = ++g_sam3_tick;
  } else {
    auto t0 = std::chrono::steady_clock::now();
    const bool run_text_gpu = use_gpu && text_use_gpu && !low_vram;
    CachedSession cs = get_or_create_cached_session(ort, text_path, num_threads, run_text_gpu, device_id);
    std::vector<std::string> in_s, out_s;
    std::vector<const char*> in_n, out_n;
    get_session_io_names(ort, cs.session, in_s, in_n, out_s, out_n);
    if (in_n.size() < 2 || out_n.size() < 2) Rcpp::stop("SAM 3 text encoder: expected 2 inputs and 2 outputs.");
    std::vector<int64_t> ids(L), msk(L);
    for (int i = 0; i < L; ++i) { ids[i] = input_ids[i]; msk[i] = attention_mask[i] ? 1 : 0; }
    const std::vector<int64_t> tdims = { 1, (int64_t)L };
    const int i_ids = sam3_name_index(in_s, "input_ids", 0);
    const int i_msk = sam3_name_index(in_s, "attention_mask", 1);
    std::vector<Sam3Input> holders(in_n.size());
    std::vector<OrtValue*> ins(in_n.size(), NULL);
    for (size_t k = 0; k < in_n.size(); ++k) {
      const std::vector<int64_t>& src = ((int)k == i_msk) ? msk : ids;
      if ((int)k != i_ids && (int)k != i_msk) Rcpp::stop("SAM 3 text encoder: unexpected input '" + in_s[k] + "'.");
      if (!sam3_int_input(ort, cs.mem_info, session_input_type(ort, cs.session, k), src, tdims, holders[k], &err)) {
        sam3_release_values(ort, ins);
        Rcpp::stop("SAM 3 text encoder input: " + err);
      }
      ins[k] = holders[k].value;
    }
    std::vector<OrtValue*> outs(out_n.size(), NULL);
    OrtStatus* st = ort->Run(cs.session, NULL, in_n.data(), (const OrtValue* const*)ins.data(), ins.size(),
                             out_n.data(), out_n.size(), outs.data());
    sam3_release_values(ort, ins);
    if (st != NULL) {
      std::string msg = ort->GetErrorMessage(st);
      ort->ReleaseStatus(st);
      sam3_release_values(ort, outs);
      Rcpp::stop("SAM 3 text encoder failed: " + msg);
    }
    Sam3TextFeatures tf;
    std::vector<float> mask_f;
    const bool ok = sam3_value_to_float(ort, outs[sam3_name_index(out_s, "text_features", 0)], tf.feat, tf.feat_dims) &&
                    sam3_value_to_float(ort, outs[sam3_name_index(out_s, "text_mask", 1)], mask_f, tf.mask_dims);
    sam3_release_values(ort, outs);
    if (!ok) Rcpp::stop("SAM 3 text encoder: could not read its outputs.");
    tf.mask.resize(mask_f.size());
    for (size_t i = 0; i < mask_f.size(); ++i) tf.mask[i] = (mask_f[i] != 0.0f) ? 1 : 0;
    if (g_sam3_text_cache.size() >= 32) {
      auto lru = g_sam3_text_cache.begin();
      for (auto it = g_sam3_text_cache.begin(); it != g_sam3_text_cache.end(); ++it)
        if (it->second.last_used < lru->second.last_used) lru = it;
      g_sam3_text_cache.erase(lru);
    }
    tf.last_used = ++g_sam3_tick;
    txt = &(g_sam3_text_cache[tkey] = tf);
    text_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  }

  // ---- 3. Exemplar boxes ---------------------------------------------------------------
  std::vector<float> box_v;
  std::vector<int64_t> lab_v;
  if (boxes.nrow() > 0 && boxes.ncol() >= 4 && orig_w > 0 && orig_h > 0) {
    for (int i = 0; i < boxes.nrow(); ++i) {
      const double x1 = std::min(boxes(i, 0), boxes(i, 2)), x2 = std::max(boxes(i, 0), boxes(i, 2));
      const double y1 = std::min(boxes(i, 1), boxes(i, 3)), y2 = std::max(boxes(i, 1), boxes(i, 3));
      if (!(x2 - x1 > 0.0) || !(y2 - y1 > 0.0)) continue;
      box_v.push_back((float)(((x1 + x2) * 0.5) / orig_w));
      box_v.push_back((float)(((y1 + y2) * 0.5) / orig_h));
      box_v.push_back((float)((x2 - x1) / orig_w));
      box_v.push_back((float)((y2 - y1) / orig_h));
      lab_v.push_back((i < box_labels.size() && box_labels[i] == 0) ? 0 : 1);
    }
  }
  if (lab_v.empty()) {
    box_v.assign(4, 0.0f);
    lab_v.assign(1, -10);
  }
  const std::vector<int64_t> box_dims = { 1, (int64_t)lab_v.size(), 4 };
  const std::vector<int64_t> lab_dims = { 1, (int64_t)lab_v.size() };

  // ---- 4. Decoder ------------------------------------------------------------------------
  auto t_dec = std::chrono::steady_clock::now();
  CachedSession cs_d = get_or_create_cached_session(ort, decoder_path, num_threads, use_gpu, device_id);
  std::vector<std::string> din_s, dout_s;
  std::vector<const char*> din_n, dout_n;
  get_session_io_names(ort, cs_d.session, din_s, din_n, dout_s, dout_n);
  if (din_n.size() < 8 || dout_n.size() < 4) Rcpp::stop("SAM 3 decoder: expected 8 inputs and 4 outputs.");
  static const char* dec_names[8] = { "fpn_feat_0", "fpn_feat_1", "fpn_feat_2", "fpn_pos_2",
                                      "text_features", "text_mask", "input_boxes", "input_boxes_labels" };
  std::vector<Sam3Input> dh(din_n.size());
  std::vector<OrtValue*> dins(din_n.size(), NULL);
  for (int slot = 0; slot < 8; ++slot) {
    const int k = sam3_name_index(din_s, dec_names[slot], slot);
    if (k < 0 || dins[k] != NULL) {
      sam3_release_values(ort, dins);
      Rcpp::stop(std::string("SAM 3 decoder: input '") + dec_names[slot] + "' not found.");
    }
    const ONNXTensorElementDataType want = session_input_type(ort, cs_d.session, k);
    bool ok;
    if (slot < 4) {
      ok = sam3_float_input(ort, cs_d.mem_info, want, vis->feat[slot].data(), vis->feat[slot].size(),
                            vis->dims[slot], dh[k], &err);
    } else if (slot == 4) {
      ok = sam3_float_input(ort, cs_d.mem_info, want, txt->feat.data(), txt->feat.size(), txt->feat_dims, dh[k], &err);
    } else if (slot == 5) {
      ok = sam3_int_input(ort, cs_d.mem_info, want, txt->mask, txt->mask_dims, dh[k], &err);
    } else if (slot == 6) {
      ok = sam3_float_input(ort, cs_d.mem_info, want, box_v.data(), box_v.size(), box_dims, dh[k], &err);
    } else {
      ok = sam3_int_input(ort, cs_d.mem_info, want, lab_v, lab_dims, dh[k], &err);
    }
    if (!ok) {
      sam3_release_values(ort, dins);
      Rcpp::stop(std::string("SAM 3 decoder input '") + dec_names[slot] + "': " + err);
    }
    dins[k] = dh[k].value;
  }
  for (size_t k = 0; k < dins.size(); ++k) {
    if (dins[k] == NULL) {
      std::string nm = din_s[k];
      sam3_release_values(ort, dins);
      Rcpp::stop("SAM 3 decoder: unexpected input '" + nm + "'.");
    }
  }
  std::vector<OrtValue*> douts(dout_n.size(), NULL);
  OrtStatus* st_d = sam3_on_gpu(cs_d)
    ? sam3_run_shrink(ort, cs_d, din_n, dins, dout_n, douts)
    : ort->Run(cs_d.session, NULL, din_n.data(), (const OrtValue* const*)dins.data(), dins.size(),
               dout_n.data(), dout_n.size(), douts.data());
  sam3_release_values(ort, dins);
  if (st_d != NULL) {
    std::string msg = ort->GetErrorMessage(st_d);
    ort->ReleaseStatus(st_d);
    sam3_release_values(ort, douts);
    Rcpp::stop("SAM 3 decoder failed: " + msg);
  }
  std::vector<float> masks_v, boxes_v, logits_v, presence_v;
  std::vector<int64_t> masks_d, boxes_d, logits_d, presence_d;
  const bool ok_out =
    sam3_value_to_float(ort, douts[sam3_name_index(dout_s, "pred_masks", 0)], masks_v, masks_d) &&
    sam3_value_to_float(ort, douts[sam3_name_index(dout_s, "pred_boxes", 1)], boxes_v, boxes_d) &&
    sam3_value_to_float(ort, douts[sam3_name_index(dout_s, "pred_logits", 2)], logits_v, logits_d) &&
    sam3_value_to_float(ort, douts[sam3_name_index(dout_s, "presence_logits", 3)], presence_v, presence_d);
  sam3_release_values(ort, douts);
  if (!ok_out) Rcpp::stop("SAM 3 decoder: could not read its outputs.");
  if (sam3_on_gpu(cs_d) && sam3_degenerate(logits_v)) sam3_stop_degenerate(cs_d, "decoder");
  decoder_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_dec).count();

  // ---- 5. Post-processing ------------------------------------------------------------
  const size_t Q = logits_v.size();
  if (boxes_v.size() < Q * 4) Rcpp::stop("SAM 3 decoder: pred_boxes and pred_logits do not match.");
  const float presence = presence_v.empty() ? 1.0f : sam3_sigmoid(presence_v[0]);
  std::vector<float> score(Q);
  std::vector<int> cand;
  for (size_t q = 0; q < Q; ++q) {
    score[q] = sam3_sigmoid(logits_v[q]) * presence;
    if (score[q] >= (float)conf_threshold) cand.push_back((int)q);
  }
  std::stable_sort(cand.begin(), cand.end(), [&](int a, int b) { return score[a] > score[b]; });
  auto box_iou = [&](int a, int b) -> float {
    const float* A = &boxes_v[(size_t)a * 4];
    const float* B = &boxes_v[(size_t)b * 4];
    const float iw = std::max(0.0f, std::min(A[2], B[2]) - std::max(A[0], B[0]));
    const float ih = std::max(0.0f, std::min(A[3], B[3]) - std::max(A[1], B[1]));
    const float inter = iw * ih;
    const float ua = std::max(0.0f, A[2] - A[0]) * std::max(0.0f, A[3] - A[1]) +
                     std::max(0.0f, B[2] - B[0]) * std::max(0.0f, B[3] - B[1]) - inter;
    return ua > 0.0f ? inter / ua : 0.0f;
  };
  std::vector<int> keep;
  for (int q : cand) {
    const float* b = &boxes_v[(size_t)q * 4];
    const double w_px = (std::min(1.0f, b[2]) - std::max(0.0f, b[0])) * orig_w;
    const double h_px = (std::min(1.0f, b[3]) - std::max(0.0f, b[1])) * orig_h;
    if (w_px < 1.0 || h_px < 1.0) continue;
    bool dup = false;
    if (iou_threshold > 0.0 && iou_threshold < 1.0) {
      for (int k : keep) if (box_iou(q, k) > (float)iou_threshold) { dup = true; break; }
    }
    if (dup) continue;
    keep.push_back(q);
    if (max_objects > 0 && (int)keep.size() >= max_objects) break;
  }

  const int n_keep = (int)keep.size();
  Rcpp::NumericMatrix res_boxes(n_keep, 4);
  Rcpp::NumericVector res_scores(n_keep);
  Rcpp::IntegerVector res_query(n_keep);
  Rcpp::List res_masks(return_masks ? n_keep : 0);
  int mh = 0, mw = 0;
  if (masks_d.size() >= 2) {
    mh = (int)masks_d[masks_d.size() - 2];
    mw = (int)masks_d[masks_d.size() - 1];
  }
  const size_t mplane = (size_t)std::max(0, mh) * (size_t)std::max(0, mw);
  for (int i = 0; i < n_keep; ++i) {
    const int q = keep[i];
    const float* b = &boxes_v[(size_t)q * 4];
    res_boxes(i, 0) = std::max(0.0, std::min(orig_w, (double)b[0] * orig_w));
    res_boxes(i, 1) = std::max(0.0, std::min(orig_h, (double)b[1] * orig_h));
    res_boxes(i, 2) = std::max(0.0, std::min(orig_w, (double)b[2] * orig_w));
    res_boxes(i, 3) = std::max(0.0, std::min(orig_h, (double)b[3] * orig_h));
    res_scores[i] = score[q];
    res_query[i] = q + 1;
    if (return_masks && mplane > 0 && masks_v.size() >= (size_t)(q + 1) * mplane) {
      const float* m = &masks_v[(size_t)q * mplane];
      Rcpp::NumericMatrix pm(mw, mh);
      for (int y = 0; y < mh; ++y)
        for (int x = 0; x < mw; ++x) pm(x, y) = sam3_sigmoid(m[(size_t)y * mw + x]);
      res_masks[i] = pm;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("boxes") = res_boxes,
    Rcpp::Named("scores") = res_scores,
    Rcpp::Named("query") = res_query,
    Rcpp::Named("masks") = res_masks,
    Rcpp::Named("presence") = presence,
    Rcpp::Named("n_queries") = (int)Q,
    Rcpp::Named("n_exemplars") = (lab_v.size() == 1 && lab_v[0] == -10) ? 0 : (int)lab_v.size(),
    Rcpp::Named("vision_cached") = vision_cached,
    Rcpp::Named("has_tracker") = vis->has_tracker,
    Rcpp::Named("timing") = Rcpp::NumericVector::create(
      Rcpp::Named("vision") = vision_sec,
      Rcpp::Named("text") = text_sec,
      Rcpp::Named("decoder") = decoder_sec)
  );
}

// Interactive click prompting with SAM 3's own tracker click decoder, reusing the unified
// vision encoder cache (`embedding`, `high0`, `high1`) so no SAM 2.1 encoding is needed.
// Returns a mw x mh probability matrix indexed (x, y), matching run_sam2_inference_cpp().
// [[Rcpp::export]]
Rcpp::NumericMatrix run_sam3_click_cpp(Rcpp::NumericVector tensor_vec,
                                       int img_h,
                                       int img_w,
                                       Rcpp::NumericVector points_x,
                                       Rcpp::NumericVector points_y,
                                       Rcpp::IntegerVector point_labels,
                                       std::string vision_path,
                                       std::string click_decoder_path,
                                       std::string lib_path,
                                       int num_threads = 0,
                                       bool use_gpu = false,
                                       int device_id = -1,
                                       int mask_select = 1,
                                       bool low_vram = false) {
  const int N = (int)points_x.size();
  if (N < 1 || points_y.size() != N || point_labels.size() != N) {
    Rcpp::stop("SAM 3 click decoder: points_x, points_y, and point_labels must have the same non-zero length.");
  }

  const OrtApi* ort = get_ort_api(lib_path);
  bool vision_cached = false;
  double vision_sec = 0.0;
  std::vector<std::string> evict_paths;
  if (use_gpu && low_vram) {
    evict_paths.push_back(click_decoder_path);
  }
  Sam3VisionFeatures* vis = sam3_get_vision_features(
    ort, tensor_vec, img_h, img_w, vision_path, num_threads, use_gpu, device_id,
    &vision_cached, &vision_sec, low_vram, &evict_paths
  );
  if (!vis->has_tracker) {
    Rcpp::stop("SAM 3 vision encoder does not include tracker outputs (embedding, high0, high1).");
  }

  std::vector<float> pt_coords((size_t)N * 2);
  std::vector<int64_t> pt_labs((size_t)N);
  for (int i = 0; i < N; ++i) {
    pt_coords[(size_t)i * 2] = (float)points_x[i];
    pt_coords[(size_t)i * 2 + 1] = (float)points_y[i];
    pt_labs[i] = (int64_t)point_labels[i];
  }
  const std::vector<int64_t> pc_dims = { 1, (int64_t)N, 2 };
  const std::vector<int64_t> pl_dims = { 1, (int64_t)N };

  CachedSession cs_c = get_or_create_cached_session(ort, click_decoder_path, num_threads, use_gpu, device_id);
  std::vector<std::string> cin_s, cout_s;
  std::vector<const char*> cin_n, cout_n;
  get_session_io_names(ort, cs_c.session, cin_s, cin_n, cout_s, cout_n);
  if (cin_n.size() < 5 || cout_n.size() < 2) {
    Rcpp::stop("SAM 3 click decoder: expected 5 inputs and at least 2 outputs.");
  }

  static const char* click_in_names[5] = { "embedding", "high0", "high1", "point_coords", "point_labels" };
  std::vector<Sam3Input> ch(cin_n.size());
  std::vector<OrtValue*> cins(cin_n.size(), NULL);
  std::string err;
  for (int slot = 0; slot < 5; ++slot) {
    const int k = sam3_name_index(cin_s, click_in_names[slot], slot);
    if (k < 0 || cins[k] != NULL) {
      sam3_release_values(ort, cins);
      Rcpp::stop(std::string("SAM 3 click decoder: input '") + click_in_names[slot] + "' not found.");
    }
    const ONNXTensorElementDataType want = session_input_type(ort, cs_c.session, k);
    bool ok = false;
    if (slot < 3) {
      ok = sam3_float_input(ort, cs_c.mem_info, want, vis->tracker_feat[slot].data(),
                            vis->tracker_feat[slot].size(), vis->tracker_dims[slot], ch[k], &err);
    } else if (slot == 3) {
      ok = sam3_float_input(ort, cs_c.mem_info, want, pt_coords.data(), pt_coords.size(), pc_dims, ch[k], &err);
    } else {
      ok = sam3_int_input(ort, cs_c.mem_info, want, pt_labs, pl_dims, ch[k], &err);
    }
    if (!ok) {
      sam3_release_values(ort, cins);
      Rcpp::stop(std::string("SAM 3 click decoder input '") + click_in_names[slot] + "': " + err);
    }
    cins[k] = ch[k].value;
  }

  std::vector<OrtValue*> couts(cout_n.size(), NULL);
  OrtStatus* st_c = ort->Run(cs_c.session, NULL, cin_n.data(), (const OrtValue* const*)cins.data(), cins.size(),
                             cout_n.data(), cout_n.size(), couts.data());
  sam3_release_values(ort, cins);
  if (st_c != NULL) {
    std::string msg = ort->GetErrorMessage(st_c);
    ort->ReleaseStatus(st_c);
    sam3_release_values(ort, couts);
    Rcpp::stop("SAM 3 click decoder failed: " + msg);
  }

  std::vector<float> masks_v, iou_v;
  std::vector<int64_t> masks_d, iou_d;
  const bool ok_out =
    sam3_value_to_float(ort, couts[sam3_name_index(cout_s, "pred_masks", 0)], masks_v, masks_d) &&
    sam3_value_to_float(ort, couts[sam3_name_index(cout_s, "iou_scores", 1)], iou_v, iou_d);
  sam3_release_values(ort, couts);
  if (!ok_out || masks_d.size() < 2) {
    Rcpp::stop("SAM 3 click decoder: could not read mask outputs.");
  }
  if (sam3_on_gpu(cs_c) && sam3_degenerate(masks_v)) sam3_stop_degenerate(cs_c, "click decoder");

  const int mh = (int)masks_d[masks_d.size() - 2];
  const int mw = (int)masks_d[masks_d.size() - 1];
  const size_t mplane = (size_t)std::max(0, mh) * (size_t)std::max(0, mw);
  const int M = (mplane > 0) ? (int)(masks_v.size() / mplane) : 0;
  if (mh <= 0 || mw <= 0 || M < 1 || (int)iou_v.size() < M) {
    Rcpp::stop("SAM 3 click decoder: invalid mask tensor dimensions.");
  }

  int start_m = 0;
  int end_m = M - 1;
  if (M == 4) {
    if (N == 1) {
      start_m = 1;
      end_m = 3;
    } else {
      size_t pos_hi = 0, pos_lo = 0;
      for (size_t j = 0; j < mplane; ++j) {
        if (masks_v[j] > 1.0f) pos_hi++;
        if (masks_v[j] > -1.0f) pos_lo++;
      }
      const float stab = (pos_lo > 0) ? ((float)pos_hi / (float)pos_lo) : 1.0f;
      if (stab >= 0.95f) {
        start_m = 0;
        end_m = 0;
      } else {
        start_m = 1;
        end_m = 3;
      }
    }
  }

  int best_idx = start_m;
  float best_score = -1e9f;
  std::vector<int> fg_counts(M, 0);
  std::vector<float> fg_ratios(M, 0.0f);
  for (int m = start_m; m <= end_m; ++m) {
    const float* ptr = &masks_v[(size_t)m * mplane];
    int fg = 0;
    for (size_t j = 0; j < mplane; ++j) if (ptr[j] > 0.0f) fg++;
    fg_counts[m] = fg;
    fg_ratios[m] = (float)fg / (float)mplane;
    float sc = iou_v[m] - ((fg_ratios[m] > 0.80f) ? 3.0f : 0.0f);
    if (sc > best_score) {
      best_score = sc;
      best_idx = m;
    }
  }

  // mask_select = 1: pick largest whole-object mask among high-IoU candidates.
  if (mask_select == 1 && end_m > start_m) {
    float max_iou = -1e9f;
    for (int m = start_m; m <= end_m; ++m) max_iou = std::max(max_iou, iou_v[m]);
    int best_area = -1;
    for (int m = start_m; m <= end_m; ++m) {
      if (fg_ratios[m] > 0.80f || iou_v[m] < max_iou - 0.15f) continue;
      if (fg_counts[m] > best_area) {
        best_area = fg_counts[m];
        best_idx = m;
      }
    }
  }

  Rcpp::NumericMatrix out_mat(mw, mh);
  const float* sel = &masks_v[(size_t)best_idx * mplane];
  for (int y = 0; y < mh; ++y) {
    for (int x = 0; x < mw; ++x) {
      out_mat(x, y) = sam3_sigmoid(sel[(size_t)y * mw + x]);
    }
  }
  return out_mat;
}

// Negative (background) PerSAM prototypes from a reviewed image, built once every object
// on it is known. Boxes are in original image pixels (columns xmin, ymin, xmax, ymax);
// the SAM 2.1 input is the image stretched to 1024 x 1024, so a pixel maps to the 64 x 64
// embedding grid by x / orig_w * 64 (column) and y / orig_h * 64 (row).
//
// * `removed_boxes` are proposals the user deleted in the review: confirmed false
//   positives, i.e. the background the model actually confused with the object. Each
//   gives one negative, averaged over its cells that do not touch an object.
// * The ring is the background around the objects: every object box is padded by its
//   own size (at least 2 cells) and only cells that do not touch any object box (boxes
//   grown by `gap` cells) and are not inside a removed box are kept. The ring cells of
//   the whole image are pooled and grouped by spherical k-means into at most
//   `max_clusters` negatives, so a background made of several materials (paper, shadow,
//   soil, a ruler) keeps one prototype per material instead of one blurred average.
//
// A negative whose cosine with any positive prototype is >= 0.95 is dropped: it is
// indistinguishable from the object and would only suppress true instances. The
// encoder output comes from the shared feature cache, so on an image that PerSAM has
// just processed this costs no backbone run.
// [[Rcpp::export]]
Rcpp::List persam_background_prototypes_cpp(Rcpp::NumericVector tensor_vec,
                                            double orig_w,
                                            double orig_h,
                                            std::string encoder_path,
                                            std::string lib_path,
                                            Rcpp::NumericMatrix object_boxes,
                                            Rcpp::NumericMatrix removed_boxes,
                                            Rcpp::List positives,
                                            int gap = 1,
                                            int max_clusters = 3,
                                            int num_threads = 0,
                                            bool use_gpu = false,
                                            int device_id = -1) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs_enc = get_or_create_cached_session(ort, encoder_path, num_threads, use_gpu, device_id);

  size_t total_img_floats = 1 * 3 * 1024 * 1024;
  std::vector<float> img_values;
  sexp_to_float(tensor_vec, img_values, total_img_floats);

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);
  OrtValue* enc_outputs[3] = { NULL, NULL, NULL };
  OrtValue* input_img_tensor = NULL;
  std::string enc_err;
  if (!sam2_encode_cached(ort, cs_enc.session, cs_enc.mem_info, run_options, encoder_path,
                          img_values, enc_outputs, &input_img_tensor, &enc_err)) {
    ort->ReleaseRunOptions(run_options);
    if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
    Rcpp::stop("SAM 2.1 Encoder Run failed: " + enc_err);
  }
  float* embed_data = NULL;
  (void)ort->GetTensorMutableData(enc_outputs[2], (void**)&embed_data);

  // Copy what is needed and release the ONNX values right away, so that no R error
  // raised below can leak them.
  std::vector<float> embed(embed_data, embed_data + (size_t)256 * 4096);
  ort->ReleaseRunOptions(run_options);
  if (input_img_tensor) ort->ReleaseValue(input_img_tensor);
  for (int i = 0; i < 3; ++i) if (enc_outputs[i]) ort->ReleaseValue(enc_outputs[i]);

  std::vector<float> inv_norm(4096, 0.0f);
  for (int cell = 0; cell < 4096; ++cell) {
    float sq = 0.0f;
    for (int c = 0; c < 256; ++c) {
      float v = embed[(size_t)c * 4096 + cell];
      sq += v * v;
    }
    inv_norm[cell] = (sq > 1e-16f) ? 1.0f / std::sqrt(sq) : 0.0f;
  }

  std::vector<std::vector<float>> pos;
  for (int i = 0; i < positives.size(); ++i) {
    if (Rf_isNull(positives[i])) continue;
    Rcpp::NumericVector pv = positives[i];
    if (pv.size() != 256) continue;
    std::vector<float> v(pv.begin(), pv.end());
    float sq = 0.0f;
    for (float x : v) sq += x * x;
    if (sq <= 1e-16f) continue;
    const float inv = 1.0f / std::sqrt(sq);
    for (float& x : v) x *= inv;
    pos.push_back(v);
  }

  // Box -> inclusive cell range on the 64 x 64 grid (row = y, column = x).
  struct CellBox { int r0, r1, k0, k1; };
  auto to_cells = [&](double xmin, double ymin, double xmax, double ymax, CellBox& cb) -> bool {
    if (!(xmax > xmin) || !(ymax > ymin) || orig_w <= 0 || orig_h <= 0) return false;
    cb.k0 = std::max(0, std::min(63, (int)std::floor(xmin / orig_w * 64.0)));
    cb.k1 = std::max(0, std::min(63, (int)std::ceil(xmax / orig_w * 64.0) - 1));
    cb.r0 = std::max(0, std::min(63, (int)std::floor(ymin / orig_h * 64.0)));
    cb.r1 = std::max(0, std::min(63, (int)std::ceil(ymax / orig_h * 64.0) - 1));
    if (cb.k1 < cb.k0) cb.k1 = cb.k0;
    if (cb.r1 < cb.r0) cb.r1 = cb.r0;
    return true;
  };
  auto read_boxes = [&](const Rcpp::NumericMatrix& m) {
    std::vector<CellBox> out;
    if (m.ncol() < 4) return out;
    for (int i = 0; i < m.nrow(); ++i) {
      CellBox cb;
      if (to_cells(m(i, 0), m(i, 1), m(i, 2), m(i, 3), cb)) out.push_back(cb);
    }
    return out;
  };
  const std::vector<CellBox> objs = read_boxes(object_boxes);
  const std::vector<CellBox> rems = read_boxes(removed_boxes);
  const int g = std::max(0, gap);

  // Cells that touch an object: every object box grown by `gap` cells.
  std::vector<unsigned char> touch(4096, 0);
  for (const CellBox& b : objs) {
    for (int r = std::max(0, b.r0 - g); r <= std::min(63, b.r1 + g); ++r)
      for (int k = std::max(0, b.k0 - g); k <= std::min(63, b.k1 + g); ++k)
        touch[(size_t)r * 64 + k] = 1;
  }
  std::vector<unsigned char> in_removed(4096, 0);
  for (const CellBox& b : rems) {
    for (int r = b.r0; r <= b.r1; ++r)
      for (int k = b.k0; k <= b.k1; ++k)
        in_removed[(size_t)r * 64 + k] = 1;
  }

  auto mean_unit = [&](const std::vector<int>& cells, std::vector<float>& out) -> bool {
    out.assign(256, 0.0f);
    if (cells.empty()) return false;
    for (int cell : cells) {
      const float s = inv_norm[cell];
      for (int c = 0; c < 256; ++c) out[c] += s * embed[(size_t)c * 4096 + cell];
    }
    float sq = 0.0f;
    for (float x : out) sq += x * x;
    if (sq <= 1e-16f) return false;
    const float inv = 1.0f / std::sqrt(sq);
    for (float& x : out) x *= inv;
    return true;
  };
  auto like_object = [&](const std::vector<float>& v) -> bool {
    for (const auto& p : pos) {
      float d = 0.0f;
      for (int c = 0; c < 256; ++c) d += p[c] * v[c];
      if (d >= 0.95f) return true;
    }
    return false;
  };

  std::vector<std::vector<float>> negatives;
  int n_removed_used = 0;
  int n_removed_cells = 0;
  for (const CellBox& b : rems) {
    std::vector<int> cells;
    for (int r = b.r0; r <= b.r1; ++r)
      for (int k = b.k0; k <= b.k1; ++k) {
        const int cell = r * 64 + k;
        if (!touch[cell] && inv_norm[cell] > 0.0f) cells.push_back(cell);
      }
    std::vector<float> v;
    if (!mean_unit(cells, v) || like_object(v)) continue;
    negatives.push_back(v);
    ++n_removed_used;
    n_removed_cells += (int)cells.size();
  }

  // Ring around the objects, padded by each object's own size.
  std::vector<unsigned char> in_ring(4096, 0);
  for (const CellBox& b : objs) {
    const int extent = std::max(b.r1 - b.r0 + 1, b.k1 - b.k0 + 1);
    const int pad = std::max(2, extent);
    for (int r = std::max(0, b.r0 - pad); r <= std::min(63, b.r1 + pad); ++r)
      for (int k = std::max(0, b.k0 - pad); k <= std::min(63, b.k1 + pad); ++k)
        in_ring[(size_t)r * 64 + k] = 1;
  }
  std::vector<int> ring;
  for (int cell = 0; cell < 4096; ++cell) {
    if (in_ring[cell] && !touch[cell] && !in_removed[cell] && inv_norm[cell] > 0.0f) ring.push_back(cell);
  }

  int n_clusters = 0;
  const int min_cells = 4;
  int k_req = std::min(std::max(1, max_clusters), (int)ring.size() / (2 * min_cells));
  if ((int)ring.size() >= min_cells && k_req < 1) k_req = 1;
  if (k_req >= 1) {
    const int n = (int)ring.size();
    auto cell_dot = [&](const std::vector<float>& cen, int cell) -> float {
      float d = 0.0f;
      for (int c = 0; c < 256; ++c) d += cen[c] * embed[(size_t)c * 4096 + cell];
      return d * inv_norm[cell];
    };
    // Farthest-point initialisation (deterministic), then spherical k-means.
    std::vector<std::vector<float>> cen;
    std::vector<int> first(1, ring[0]);
    std::vector<float> c0;
    mean_unit(first, c0);
    cen.push_back(c0);
    std::vector<float> best(n, -2.0f);
    while ((int)cen.size() < k_req) {
      int far_i = -1;
      float far_v = 2.0f;
      for (int i = 0; i < n; ++i) {
        best[i] = std::max(best[i], cell_dot(cen.back(), ring[i]));
        if (best[i] < far_v) { far_v = best[i]; far_i = i; }
      }
      if (far_i < 0) break;
      std::vector<int> one(1, ring[far_i]);
      std::vector<float> ci;
      if (!mean_unit(one, ci)) break;
      cen.push_back(ci);
    }
    std::vector<int> assign(n, 0);
    for (int it = 0; it < 15; ++it) {
      bool changed = false;
      for (int i = 0; i < n; ++i) {
        int bi = 0;
        float bv = -2.0f;
        for (int j = 0; j < (int)cen.size(); ++j) {
          const float d = cell_dot(cen[j], ring[i]);
          if (d > bv) { bv = d; bi = j; }
        }
        if (assign[i] != bi) { changed = true; assign[i] = bi; }
      }
      for (int j = 0; j < (int)cen.size(); ++j) {
        std::vector<int> members;
        for (int i = 0; i < n; ++i) if (assign[i] == j) members.push_back(ring[i]);
        std::vector<float> cj;
        if (mean_unit(members, cj)) cen[j] = cj;
      }
      if (!changed && it > 0) break;
    }
    for (int j = 0; j < (int)cen.size(); ++j) {
      std::vector<int> members;
      for (int i = 0; i < n; ++i) if (assign[i] == j) members.push_back(ring[i]);
      if ((int)members.size() < min_cells) continue;
      std::vector<float> v;
      if (!mean_unit(members, v) || like_object(v)) continue;
      // k-means splits a uniform background into near-identical groups; keep one.
      bool dup = false;
      for (size_t q = negatives.size() - (size_t)n_clusters; q < negatives.size() && !dup; ++q) {
        float d = 0.0f;
        for (int c = 0; c < 256; ++c) d += negatives[q][c] * v[c];
        dup = (d >= 0.95f);
      }
      if (dup) continue;
      negatives.push_back(v);
      ++n_clusters;
    }
  }

  Rcpp::List neg_ret(negatives.size());
  for (size_t i = 0; i < negatives.size(); ++i) neg_ret[i] = Rcpp::wrap(negatives[i]);
  return Rcpp::List::create(
    Rcpp::Named("negative") = neg_ret,
    Rcpp::Named("n_removed") = n_removed_used,
    Rcpp::Named("n_removed_cells") = n_removed_cells,
    Rcpp::Named("n_ring_cells") = (int)ring.size(),
    Rcpp::Named("n_ring_clusters") = n_clusters
  );
}

// [[Rcpp::export]]
Rcpp::List inspect_onnx_model_cpp(std::string model_path, std::string lib_path) {
  const OrtApi* ort = get_ort_api(lib_path);
  OrtEnv* env = NULL;
  (void)ort->CreateEnv(ORT_LOGGING_LEVEL_ERROR, "pliman_inspect", &env);
  OrtSessionOptions* session_options = NULL;
  (void)ort->CreateSessionOptions(&session_options);
  (void)ort->SetSessionLogSeverityLevel(session_options, ORT_LOGGING_LEVEL_ERROR);
  OrtSession* session = NULL;
#ifdef _WIN32
  int size_needed = MultiByteToWideChar(CP_UTF8, 0, model_path.c_str(), (int)model_path.size(), NULL, 0);
  std::wstring wmodel_path(size_needed, 0);
  MultiByteToWideChar(CP_UTF8, 0, model_path.c_str(), (int)model_path.size(), &wmodel_path[0], size_needed);
  (void)ort->CreateSession(env, wmodel_path.c_str(), session_options, &session);
#else
  (void)ort->CreateSession(env, model_path.c_str(), session_options, &session);
#endif

  if (!session) {
    ort->ReleaseSessionOptions(session_options);
    ort->ReleaseEnv(env);
    return Rcpp::List::create(Rcpp::Named("error") = "Failed to create session");
  }

  OrtAllocator* allocator = NULL;
  (void)ort->GetAllocatorWithDefaultOptions(&allocator);

  size_t num_inputs = 0;
  (void)ort->SessionGetInputCount(session, &num_inputs);
  Rcpp::CharacterVector in_names(num_inputs);
  Rcpp::IntegerVector in_types(num_inputs);
  Rcpp::List in_shapes(num_inputs);

  for (size_t i = 0; i < num_inputs; ++i) {
    char* name = NULL;
    (void)ort->SessionGetInputName(session, i, allocator, &name);
    in_names[i] = std::string(name);
    allocator->Free(allocator, name);

    OrtTypeInfo* type_info = NULL;
    (void)ort->SessionGetInputTypeInfo(session, i, &type_info);
    const OrtTensorTypeAndShapeInfo* shape_info = NULL;
    (void)ort->CastTypeInfoToTensorInfo(type_info, &shape_info);
    ONNXTensorElementDataType elem_type = ONNX_TENSOR_ELEMENT_DATA_TYPE_UNDEFINED;
    if (shape_info) {
      (void)ort->GetTensorElementType(shape_info, &elem_type);
      size_t num_dims = 0;
      (void)ort->GetDimensionsCount(shape_info, &num_dims);
      std::vector<int64_t> dims(num_dims);
      (void)ort->GetDimensions(shape_info, dims.data(), num_dims);
      Rcpp::NumericVector d_vec(num_dims);
      for (size_t d = 0; d < num_dims; ++d) d_vec[d] = (double)dims[d];
      in_shapes[i] = d_vec;
    } else {
      in_shapes[i] = Rcpp::NumericVector::create();
    }
    in_types[i] = (int)elem_type;
    ort->ReleaseTypeInfo(type_info);
  }

  size_t num_outputs = 0;
  (void)ort->SessionGetOutputCount(session, &num_outputs);
  Rcpp::CharacterVector out_names(num_outputs);
  Rcpp::List out_shapes(num_outputs);
  Rcpp::IntegerVector out_types(num_outputs);
  for (size_t i = 0; i < num_outputs; ++i) {
    char* name = NULL;
    (void)ort->SessionGetOutputName(session, i, allocator, &name);
    out_names[i] = std::string(name);
    allocator->Free(allocator, name);

    OrtTypeInfo* type_info = NULL;
    (void)ort->SessionGetOutputTypeInfo(session, i, &type_info);
    const OrtTensorTypeAndShapeInfo* shape_info = NULL;
    (void)ort->CastTypeInfoToTensorInfo(type_info, &shape_info);
    ONNXTensorElementDataType elem_type = ONNX_TENSOR_ELEMENT_DATA_TYPE_UNDEFINED;
    if (shape_info) {
      (void)ort->GetTensorElementType(shape_info, &elem_type);
      size_t num_dims = 0;
      (void)ort->GetDimensionsCount(shape_info, &num_dims);
      std::vector<int64_t> dims(num_dims);
      (void)ort->GetDimensions(shape_info, dims.data(), num_dims);
      Rcpp::NumericVector d_vec(num_dims);
      for (size_t d = 0; d < num_dims; ++d) d_vec[d] = (double)dims[d];
      out_shapes[i] = d_vec;
    } else {
      out_shapes[i] = Rcpp::NumericVector::create();
    }
    out_types[i] = (int)elem_type;
    ort->ReleaseTypeInfo(type_info);
  }

  ort->ReleaseSession(session);
  ort->ReleaseSessionOptions(session_options);
  ort->ReleaseEnv(env);

  return Rcpp::List::create(
    Rcpp::Named("inputs") = in_names,
    Rcpp::Named("types") = in_types,
    Rcpp::Named("shapes") = in_shapes,
    Rcpp::Named("outputs") = out_names,
    Rcpp::Named("output_shapes") = out_shapes,
    Rcpp::Named("output_types") = out_types
  );
}

// --------------------------------------------------------------------------
// Helper: Dynamically retrieve all input and output names from session
// --------------------------------------------------------------------------
static void get_session_io_names(const OrtApi* ort, OrtSession* session,
                                 std::vector<std::string>& in_names_str,
                                 std::vector<const char*>& in_names,
                                 std::vector<std::string>& out_names_str,
                                 std::vector<const char*>& out_names) {
  auto it_meta = g_session_meta_by_ptr.find(session);
  if (it_meta != g_session_meta_by_ptr.end() && it_meta->second != NULL) {
    const SessionMeta& m = *it_meta->second;
    in_names_str = m.in_names_str;
    out_names_str = m.out_names_str;
    in_names.resize(in_names_str.size());
    out_names.resize(out_names_str.size());
    for (size_t i = 0; i < in_names_str.size(); ++i) in_names[i] = in_names_str[i].c_str();
    for (size_t i = 0; i < out_names_str.size(); ++i) out_names[i] = out_names_str[i].c_str();
    return;
  }
  OrtAllocator* allocator = NULL;
  (void)ort->GetAllocatorWithDefaultOptions(&allocator);
  size_t num_inputs = 0;
  (void)ort->SessionGetInputCount(session, &num_inputs);
  in_names_str.resize(num_inputs);
  in_names.resize(num_inputs);
  for (size_t i = 0; i < num_inputs; ++i) {
    char* name = NULL;
    (void)ort->SessionGetInputName(session, i, allocator, &name);
    in_names_str[i] = std::string(name ? name : "input");
    if (name) allocator->Free(allocator, name);
    in_names[i] = in_names_str[i].c_str();
  }

  size_t num_outputs = 0;
  (void)ort->SessionGetOutputCount(session, &num_outputs);
  out_names_str.resize(num_outputs);
  out_names.resize(num_outputs);
  for (size_t i = 0; i < num_outputs; ++i) {
    char* name = NULL;
    (void)ort->SessionGetOutputName(session, i, allocator, &name);
    out_names_str[i] = std::string(name ? name : "output");
    if (name) allocator->Free(allocator, name);
    out_names[i] = out_names_str[i].c_str();
  }
}

// [[Rcpp::export]]
Rcpp::NumericMatrix run_depth_anything_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    int orig_w,
    int orig_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  size_t in_dim_count = 4;
  OrtTypeInfo* type_info = NULL;
  if (ort->SessionGetInputTypeInfo(session, 0, &type_info) == NULL && type_info != NULL) {
    const OrtTensorTypeAndShapeInfo* tensor_info = NULL;
    if (ort->CastTypeInfoToTensorInfo(type_info, &tensor_info) == NULL && tensor_info != NULL) {
      ort->GetDimensionsCount(tensor_info, &in_dim_count);
    }
    ort->ReleaseTypeInfo(type_info);
  }

  int64_t in_shape[5];
  size_t shape_len = (in_dim_count == 5) ? 5 : 4;
  if (in_dim_count == 5) {
    in_shape[0] = 1;
    in_shape[1] = 1;
    in_shape[2] = 3;
    in_shape[3] = in_h;
    in_shape[4] = in_w;
  } else {
    in_shape[0] = 1;
    in_shape[1] = 3;
    in_shape[2] = in_h;
    in_shape[3] = in_w;
  }

  size_t total_floats = (size_t)(3 * in_h * in_w);
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);

  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, input_vals.data(), total_floats * sizeof(float),
    in_shape, shape_len, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("Depth Anything V2 run failed: " + msg);
  }

  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  Rcpp::NumericMatrix depth_mat(orig_w, orig_h);
  for (int oy = 0; oy < orig_h; ++oy) {
    float src_y = (oy + 0.5f) / (float)orig_h * (float)in_h - 0.5f;
    int y0 = std::max(0, std::min(in_h - 1, (int)std::floor(src_y)));
    int y1 = std::max(0, std::min(in_h - 1, y0 + 1));
    float dy = src_y - (float)y0;

    for (int ox = 0; ox < orig_w; ++ox) {
      float src_x = (ox + 0.5f) / (float)orig_w * (float)in_w - 0.5f;
      int x0 = std::max(0, std::min(in_w - 1, (int)std::floor(src_x)));
      int x1 = std::max(0, std::min(in_w - 1, x0 + 1));
      float dx = src_x - (float)x0;

      float v00 = out_data[(size_t)y0 * in_w + x0];
      float v01 = out_data[(size_t)y0 * in_w + x1];
      float v10 = out_data[(size_t)y1 * in_w + x0];
      float v11 = out_data[(size_t)y1 * in_w + x1];

      depth_mat(ox, oy) = (1.0f - dy) * ((1.0f - dx) * v00 + dx * v01) +
                          dy * ((1.0f - dx) * v10 + dx * v11);
    }
  }

  ort->ReleaseValue(out_tensor);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return depth_mat;
}

// Helper: bilinearly resample a 2D row-major float plane [in_w x in_h] -> Rcpp::NumericMatrix(orig_w, orig_h)
static Rcpp::NumericMatrix da3_bilinear_resize(const float* src, int in_w, int in_h, int orig_w, int orig_h) {
  Rcpp::NumericMatrix out(orig_w, orig_h);
  double* out_ptr = REAL(out);
  #pragma omp parallel for schedule(static) if((long long)orig_w * orig_h > 40000)
  for (int oy = 0; oy < orig_h; ++oy) {
    float src_y = ((float)oy + 0.5f) / (float)orig_h * (float)in_h - 0.5f;
    int y0 = std::max(0, std::min(in_h - 1, (int)std::floor(src_y)));
    int y1 = std::max(0, std::min(in_h - 1, y0 + 1));
    float dy = src_y - (float)y0;
    const float* r0 = src + (size_t)y0 * in_w;
    const float* r1 = src + (size_t)y1 * in_w;
    for (int ox = 0; ox < orig_w; ++ox) {
      float src_x = ((float)ox + 0.5f) / (float)orig_w * (float)in_w - 0.5f;
      int x0 = std::max(0, std::min(in_w - 1, (int)std::floor(src_x)));
      int x1 = std::max(0, std::min(in_w - 1, x0 + 1));
      float dx = src_x - (float)x0;
      float v00 = r0[x0], v01 = r0[x1];
      float v10 = r1[x0], v11 = r1[x1];
      out_ptr[(size_t)oy * orig_w + ox] =
        (double)((1.0f - dy) * ((1.0f - dx) * v00 + dx * v01) +
                 dy * ((1.0f - dx) * v10 + dx * v11));
    }
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::List run_depth_anything_v3_cpp(
    Rcpp::NumericVector tensor_vec,
    int n_views,
    int in_w,
    int in_h,
    Rcpp::IntegerVector orig_w,
    Rcpp::IntegerVector orig_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  if (n_views < 1) Rcpp::stop("n_views must be >= 1.");
  if (orig_w.size() != n_views || orig_h.size() != n_views) {
    Rcpp::stop("orig_w and orig_h lengths must match n_views.");
  }

  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  size_t in_dim_count = 5;
  OrtTypeInfo* type_info = NULL;
  if (ort->SessionGetInputTypeInfo(session, 0, &type_info) == NULL && type_info != NULL) {
    const OrtTensorTypeAndShapeInfo* tensor_info = NULL;
    if (ort->CastTypeInfoToTensorInfo(type_info, &tensor_info) == NULL && tensor_info != NULL) {
      ort->GetDimensionsCount(tensor_info, &in_dim_count);
    }
    ort->ReleaseTypeInfo(type_info);
  }

  int64_t in_shape[5];
  size_t shape_len = (in_dim_count == 5) ? 5 : 4;
  int eff_views = (in_dim_count == 5) ? n_views : 1;
  if (in_dim_count == 5) {
    in_shape[0] = 1;
    in_shape[1] = n_views;
    in_shape[2] = 3;
    in_shape[3] = in_h;
    in_shape[4] = in_w;
  } else {
    if (n_views > 1) {
      Rcpp::stop("Multi-view inference requires a 5D Depth Anything 3 ONNX model.");
    }
    in_shape[0] = 1;
    in_shape[1] = 3;
    in_shape[2] = in_h;
    in_shape[3] = in_w;
  }

  size_t total_floats = (size_t)eff_views * 3 * (size_t)in_h * (size_t)in_w;
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);

  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, input_vals.data(), total_floats * sizeof(float),
    in_shape, shape_len, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t n_out = out_names.size();
  std::vector<OrtValue*> out_tensors(n_out, NULL);
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), n_out, out_tensors.data()
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    for (size_t k = 0; k < n_out; ++k) {
      if (out_tensors[k] != NULL) ort->ReleaseValue(out_tensors[k]);
    }
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("Depth Anything 3 run failed: " + msg);
  }

  // Locate output indices by name (with positional fallback)
  int idx_depth = 0;
  int idx_conf = -1;
  int idx_ext = -1;
  int idx_int = -1;
  for (size_t k = 0; k < n_out; ++k) {
    if (out_names_str[k] == "predicted_depth" || out_names_str[k] == "depth") idx_depth = (int)k;
    else if (out_names_str[k] == "confidence") idx_conf = (int)k;
    else if (out_names_str[k] == "extrinsics") idx_ext = (int)k;
    else if (out_names_str[k] == "intrinsics") idx_int = (int)k;
  }

  const size_t plane = (size_t)in_w * (size_t)in_h;

  float* depth_data = NULL;
  (void)ort->GetTensorMutableData(out_tensors[idx_depth], (void**)&depth_data);

  Rcpp::List depth_list(n_views);
  for (int v = 0; v < n_views; ++v) {
    depth_list[v] = da3_bilinear_resize(depth_data + (size_t)v * plane, in_w, in_h, orig_w[v], orig_h[v]);
  }

  Rcpp::RObject conf_out = R_NilValue;
  if (idx_conf >= 0 && out_tensors[idx_conf] != NULL) {
    float* conf_data = NULL;
    (void)ort->GetTensorMutableData(out_tensors[idx_conf], (void**)&conf_data);
    Rcpp::List conf_list(n_views);
    for (int v = 0; v < n_views; ++v) {
      conf_list[v] = da3_bilinear_resize(conf_data + (size_t)v * plane, in_w, in_h, orig_w[v], orig_h[v]);
    }
    conf_out = conf_list;
  }

  Rcpp::RObject ext_out = R_NilValue;
  if (idx_ext >= 0 && out_tensors[idx_ext] != NULL) {
    float* ext_data = NULL;
    (void)ort->GetTensorMutableData(out_tensors[idx_ext], (void**)&ext_data);
    Rcpp::List ext_list(n_views);
    for (int v = 0; v < n_views; ++v) {
      Rcpp::NumericMatrix E(3, 4);
      const float* ep = ext_data + (size_t)v * 12;
      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 4; ++c) {
          E(r, c) = (double)ep[r * 4 + c];
        }
      }
      ext_list[v] = E;
    }
    ext_out = ext_list;
  }

  Rcpp::RObject int_out = R_NilValue;
  if (idx_int >= 0 && out_tensors[idx_int] != NULL) {
    float* int_data = NULL;
    (void)ort->GetTensorMutableData(out_tensors[idx_int], (void**)&int_data);
    Rcpp::List int_list(n_views);
    for (int v = 0; v < n_views; ++v) {
      Rcpp::NumericMatrix K(3, 3);
      const float* kp = int_data + (size_t)v * 9;
      double sx = (double)orig_w[v] / (double)in_w;
      double sy = (double)orig_h[v] / (double)in_h;
      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
          K(r, c) = (double)kp[r * 3 + c];
        }
      }
      K(0, 0) *= sx; K(0, 1) *= sx; K(0, 2) *= sx;
      K(1, 0) *= sy; K(1, 1) *= sy; K(1, 2) *= sy;
      int_list[v] = K;
    }
    int_out = int_list;
  }

  for (size_t k = 0; k < n_out; ++k) {
    if (out_tensors[k] != NULL) ort->ReleaseValue(out_tensors[k]);
  }
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return Rcpp::List::create(
    Rcpp::Named("depth") = depth_list,
    Rcpp::Named("confidence") = conf_out,
    Rcpp::Named("extrinsics") = ext_out,
    Rcpp::Named("intrinsics") = int_out
  );
}

// [[Rcpp::export]]
Rcpp::List da3_unproject_points_cpp(
    Rcpp::List imgs,
    Rcpp::List depths,
    Rcpp::List confs,
    Rcpp::List extrinsics,
    Rcpp::List intrinsics,
    double conf_threshold = 0.0,
    int stride = 2,
    double max_depth = 0.0
) {
  int n_views = depths.size();
  if (n_views < 1) Rcpp::stop("depths must contain at least 1 view.");
  if (stride < 1) stride = 1;

  bool has_confs = (confs.size() == n_views);
  std::vector<double> pts_x, pts_y, pts_z;
  std::vector<double> col_r, col_g, col_b;

  for (int v = 0; v < n_views; ++v) {
    Rcpp::NumericMatrix d_mat = Rcpp::as<Rcpp::NumericMatrix>(depths[v]);
    int w = d_mat.nrow();
    int h = d_mat.ncol();
    const double* d_ptr = REAL(d_mat);

    const double* c_ptr = NULL;
    Rcpp::NumericMatrix c_mat;
    if (has_confs && !Rf_isNull(confs[v])) {
      c_mat = Rcpp::as<Rcpp::NumericMatrix>(confs[v]);
      if (c_mat.nrow() == w && c_mat.ncol() == h) c_ptr = REAL(c_mat);
    }

    Rcpp::NumericMatrix E = Rcpp::as<Rcpp::NumericMatrix>(extrinsics[v]);
    Rcpp::NumericMatrix K = Rcpp::as<Rcpp::NumericMatrix>(intrinsics[v]);
    double fx = K(0, 0), fy = K(1, 1), cx = K(0, 2), cy = K(1, 2);
    if (std::abs(fx) < 1e-6) fx = (double)w;
    if (std::abs(fy) < 1e-6) fy = (double)h;

    double r00 = E(0, 0), r01 = E(0, 1), r02 = E(0, 2), t0 = E(0, 3);
    double r10 = E(1, 0), r11 = E(1, 1), r12 = E(1, 2), t1 = E(1, 3);
    double r20 = E(2, 0), r21 = E(2, 1), r22 = E(2, 2), t2 = E(2, 3);

    SEXP img_sexp = imgs[v];
    bool is_raw = (TYPEOF(img_sexp) == RAWSXP);
    const unsigned char* raw_p = is_raw ? RAW(img_sexp) : NULL;
    const double* dbl_p = is_raw ? NULL : REAL(img_sexp);
    Rcpp::IntegerVector idims = Rf_getAttrib(img_sexp, R_DimSymbol);
    int nch = (idims.size() >= 3) ? idims[2] : 1;
    size_t img_plane = (size_t)w * (size_t)h;

    for (int oy = 0; oy < h; oy += stride) {
      for (int ox = 0; ox < w; ox += stride) {
        size_t pidx = (size_t)oy * (size_t)w + (size_t)ox;
        double d = d_ptr[pidx];
        if (!std::isfinite(d) || d <= 1e-6) continue;
        if (max_depth > 0.0 && d > max_depth) continue;
        if (c_ptr != NULL && c_ptr[pidx] < conf_threshold) continue;

        double xc = ((double)ox - cx) * d / fx;
        double yc = ((double)oy - cy) * d / fy;
        double zc = d;

        // p_world = R^T * (p_cam - t)
        double dx = xc - t0;
        double dy = yc - t1;
        double dz = zc - t2;
        double xw = r00 * dx + r10 * dy + r20 * dz;
        double yw = r01 * dx + r11 * dy + r21 * dz;
        double zw = r02 * dx + r12 * dy + r22 * dz;

        pts_x.push_back(xw);
        pts_y.push_back(yw);
        pts_z.push_back(zw);

        double rr = 0.5, gg = 0.5, bb = 0.5;
        if (is_raw) {
          rr = (double)raw_p[pidx] / 255.0;
          gg = (nch >= 2) ? ((double)raw_p[pidx + img_plane] / 255.0) : rr;
          bb = (nch >= 3) ? ((double)raw_p[pidx + 2 * img_plane] / 255.0) : rr;
        } else {
          rr = dbl_p[pidx];
          gg = (nch >= 2) ? dbl_p[pidx + img_plane] : rr;
          bb = (nch >= 3) ? dbl_p[pidx + 2 * img_plane] : rr;
        }
        col_r.push_back(rr);
        col_g.push_back(gg);
        col_b.push_back(bb);
      }
    }
  }

  size_t m = pts_x.size();
  Rcpp::NumericMatrix points(m, 3);
  Rcpp::NumericMatrix colors(m, 3);
  for (size_t i = 0; i < m; ++i) {
    points(i, 0) = pts_x[i];
    points(i, 1) = pts_y[i];
    points(i, 2) = pts_z[i];
    colors(i, 0) = col_r[i];
    colors(i, 1) = col_g[i];
    colors(i, 2) = col_b[i];
  }

  return Rcpp::List::create(
    Rcpp::Named("points") = points,
    Rcpp::Named("colors") = colors
  );
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix run_yolo_sem_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    int orig_w,
    int orig_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int64_t in_shape[4] = {1, 3, in_h, in_w};
  size_t total_floats = (size_t)(3 * in_h * in_w);
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);

  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, input_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("YOLO Semantic Segmentation run failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensor, &shape_info);
  ONNXTensorElementDataType elem_type = ONNX_TENSOR_ELEMENT_DATA_TYPE_UNDEFINED;
  (void)ort->GetTensorElementType(shape_info, &elem_type);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info);

  void* raw_out = NULL;
  (void)ort->GetTensorMutableData(out_tensor, &raw_out);

  float pad_x = 0.0f;
  float pad_y = 0.0f;
  float gain = 1.0f;
  bool has_lb = false;
  if (tensor_vec.hasAttribute("pad_x") && tensor_vec.hasAttribute("pad_y") && tensor_vec.hasAttribute("gain")) {
    pad_x = (float)Rcpp::as<double>(tensor_vec.attr("pad_x"));
    pad_y = (float)Rcpp::as<double>(tensor_vec.attr("pad_y"));
    gain = (float)Rcpp::as<double>(tensor_vec.attr("gain"));
    has_lb = true;
  }

  Rcpp::IntegerMatrix sem_mat(orig_w, orig_h);

  for (int oy = 0; oy < orig_h; ++oy) {
    int sy;
    if (has_lb) {
      float sy_f = (float)oy * gain + pad_y;
      sy = std::min(in_h - 1, std::max(0, (int)std::round(sy_f)));
    } else {
      sy = std::min(in_h - 1, std::max(0, (int)std::floor((oy + 0.5f) / (float)orig_h * (float)in_h)));
    }
    size_t row_offset = (size_t)sy * in_w;
    for (int ox = 0; ox < orig_w; ++ox) {
      int sx;
      if (has_lb) {
        float sx_f = (float)ox * gain + pad_x;
        sx = std::min(in_w - 1, std::max(0, (int)std::round(sx_f)));
      } else {
        sx = std::min(in_w - 1, std::max(0, (int)std::floor((ox + 0.5f) / (float)orig_w * (float)in_w)));
      }
      size_t idx = row_offset + sx;
      int cid = 0;
      if (elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_UINT8) {
        cid = (int)((uint8_t*)raw_out)[idx];
      } else if (elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64) {
        cid = (int)((int64_t*)raw_out)[idx];
      } else if (elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32) {
        cid = ((int32_t*)raw_out)[idx];
      } else if (elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) {
        cid = (int)((float*)raw_out)[idx];
      }
      sem_mat(ox, oy) = cid;
    }
  }

  ort->ReleaseValue(out_tensor);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return sem_mat;
}

// Human-readable shape, used in the error messages of the extra-input checks.
static std::string shape_to_string(const std::vector<int64_t>& d) {
  std::string s = "(";
  for (size_t i = 0; i < d.size(); ++i) {
    if (i) s += ", ";
    s += std::to_string((long long)d[i]);
  }
  return s + ")";
}

static std::string onnx_type_name(ONNXTensorElementDataType t) {
  switch (t) {
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT: return "float";
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16: return "float16";
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_DOUBLE: return "double";
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64: return "int64";
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32: return "int32";
    case ONNX_TENSOR_ELEMENT_DATA_TYPE_UINT8: return "uint8";
    default: return "other";
  }
}

// Index of the image input of a panoptic graph: models are not required to list it
// first (the TAO OneFormer export puts `task_tokens` next to `images`, and Mask2Former
// exports name it `pixel_values`). Canonical names win; otherwise the only 4-D input
// with 3 (or dynamic) channels is the image.
static int panoptic_image_input_index(const SessionMeta& m,
                                      const std::vector<std::string>& names) {
  static const char* preferred[] = {
    "images", "image", "pixel_values", "pixels", "input", "input.1", "input_1", "x"
  };
  const size_t n_pref = sizeof(preferred) / sizeof(preferred[0]);
  for (size_t k = 0; k < n_pref; ++k) {
    for (size_t i = 0; i < names.size(); ++i) {
      if (names[i] == preferred[k]) return (int)i;
    }
  }
  for (size_t i = 0; i < m.in_dims.size(); ++i) {
    const std::vector<int64_t>& d = m.in_dims[i];
    if (d.size() == 4 && (d[1] == 3 || d[1] <= 0)) return (int)i;
  }
  for (size_t i = 0; i < m.in_dims.size(); ++i) {
    if (m.in_dims[i].size() == 4) return (int)i;
  }
  return 0;
}

// ---------------------------------------------------------------------------
// Panoptic segmentation (Mask2Former / MaskFormer-style "mask classification")
//
// Model contract (see inst/python/export_panoptic_onnx.py):
//   input  : float32 [1, 3, S, S]  ImageNet-normalized, letterboxed at top-left
//   outputs: class_queries_logits [1, Q, C + 1]  (last column = "no object")
//            masks_queries_logits [1, Q, mh, mw] (usually S / 4)
//
// Post-processing follows transformers' post_process_panoptic_segmentation():
//   1. softmax over classes; keep queries whose best label is not "no object"
//      and whose score > score_threshold;
//   2. every output pixel is assigned to argmax_k(sigmoid(mask_k) * score_k);
//   3. a query becomes a segment when the pixels it won cover more than
//      overlap_threshold of its own (sigmoid >= mask_threshold) area;
//   4. stuff classes (not in thing_ids) are fused into one segment per class.
// Masks are bilinearly sampled straight from the low-resolution logits at each
// output pixel (letterbox undone in the same step), so no full-size per-query
// planes are ever allocated.
//
// Returns the panoptic id map (orig_w x orig_h, EBImage x-first layout; 0 = void)
// and one row per segment.
// [[Rcpp::export]]
Rcpp::List run_panoptic_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_size,
    int valid_w,
    int valid_h,
    int orig_w,
    int orig_h,
    std::string model_path,
    std::string lib_path,
    Rcpp::IntegerVector thing_ids,
    double score_threshold = 0.8,
    double overlap_threshold = 0.8,
    double mask_threshold = 0.5,
    bool fuse_stuff = true,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1,
    SEXP extra_inputs = R_NilValue,
    int in_w = 0,
    int in_h = 0,
    int off_x = 0,
    int off_y = 0
) {
  if (in_w <= 0) in_w = in_size;
  if (in_h <= 0) in_h = in_size;
  if (in_size <= 0 || orig_w <= 0 || orig_h <= 0 || in_w <= 0 || in_h <= 0) {
    Rcpp::stop("run_panoptic_cpp: invalid sizes.");
  }
  valid_w = std::max(1, std::min(valid_w, in_w));
  valid_h = std::max(1, std::min(valid_h, in_h));
  if (off_x < 0 || off_y < 0) Rcpp::stop("run_panoptic_cpp: invalid padding offsets.");

  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);


  // Input: the letterbox padding is set to 0 (the normalized mean color), as the
  // Hugging Face image processor pads after normalization.
  const size_t SW = (size_t)in_w;
  const size_t SH = (size_t)in_h;
  const size_t total_floats = 3 * SW * SH;
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);
  if (valid_w < in_w || valid_h < in_h) {
    for (size_t c = 0; c < 3; ++c) {
      float* plane = input_vals.data() + c * SW * SH;
      for (size_t y = 0; y < SH; ++y) {
        const bool row_pad = (int)y < off_y || (int)y >= off_y + valid_h;
        for (size_t x = 0; x < SW; ++x) {
          if (row_pad || (int)x < off_x || (int)x >= off_x + valid_w) plane[y * SW + x] = 0.0f;
        }
      }
    }
  }

  // ---- inputs -------------------------------------------------------------
  // Most panoptic exports take a single image tensor. Some (e.g. the NVIDIA TAO
  // OneFormer) declare a second input such as `task_tokens`; those come from R in
  // `extra_inputs` (name -> list(values, dims)) and must be fed in session order.
  const SessionMeta* meta = cs.meta;
  const int n_in = (int)in_names.size();
  const int img_idx = (meta != NULL) ? panoptic_image_input_index(*meta, in_names_str) : 0;
  Rcpp::List extra_lst = Rf_isNull(extra_inputs) ? Rcpp::List::create() : Rcpp::List(extra_inputs);

  std::vector<std::vector<float> > f_buf(n_in);
  std::vector<std::vector<int64_t> > i64_buf(n_in);
  std::vector<std::vector<int32_t> > i32_buf(n_in);
  std::vector<OrtValue*> in_tensors(n_in, NULL);

  for (int i = 0; i < n_in; ++i) {
    if (i == img_idx) {
      int64_t in_shape[4] = {1, 3, (int64_t)in_h, (int64_t)in_w};
      (void)ort->CreateTensorWithDataAsOrtValue(
        memory_info, input_vals.data(), total_floats * sizeof(float),
        in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensors[i]
      );
      if (in_tensors[i] == NULL) Rcpp::stop("Could not create the panoptic image tensor.");
      continue;
    }

    const std::string nm = in_names_str[i];
    if (!extra_lst.containsElementNamed(nm.c_str())) {
      Rcpp::stop("The panoptic model expects input '%s', which was not provided. "
                 "Models with extra inputs (e.g. OneFormer `task_tokens`) need "
                 "`extra_inputs = list(%s = ...)`; `task = \"panoptic\"` builds the "
                 "OneFormer task token automatically.", nm, nm);
    }
    Rcpp::List spec = Rcpp::as<Rcpp::List>(extra_lst[nm.c_str()]);
    Rcpp::NumericVector vals = spec["values"];
    std::vector<int64_t> dims;
    if (spec.containsElementNamed("dims") && !Rf_isNull(spec["dims"])) {
      Rcpp::IntegerVector d = spec["dims"];
      dims.assign(d.begin(), d.end());
    }
    if (dims.empty() && meta != NULL && i < (int)meta->in_dims.size()) {
      dims = meta->in_dims[i];
    }
    bool dynamic = dims.empty();
    size_t known = 1;
    int n_dyn = 0;
    for (size_t k = 0; k < dims.size(); ++k) {
      if (dims[k] <= 0) { dynamic = true; n_dyn++; }
      else known *= (size_t)dims[k];
    }
    // Resolve a single dynamic dimension (typically the batch axis, e.g. (-1, 77))
    // from the number of values supplied.
    if (dynamic && n_dyn == 1 && known > 0 && (size_t)vals.size() % known == 0) {
      for (size_t k = 0; k < dims.size(); ++k) {
        if (dims[k] <= 0) dims[k] = (int64_t)((size_t)vals.size() / known);
      }
      dynamic = false;
    }
    size_t expected = 1;
    for (size_t k = 0; k < dims.size(); ++k) expected *= (size_t)std::max<int64_t>(dims[k], 1);
    if (dynamic || expected != (size_t)vals.size()) {
      Rcpp::stop("Extra input '%s' has %d values but the model expects shape %s. "
                 "Pass `extra_inputs = list(%s = as.numeric(...))` with one value per "
                 "element, or `array(values, dim = c(...))` to also set the shape.",
                 nm, (int)vals.size(), shape_to_string(dims).c_str(), nm);
    }

    ONNXTensorElementDataType et = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
    if (meta != NULL && i < (int)meta->in_types.size()) et = meta->in_types[i];
    if (et == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) {
      f_buf[i].assign(vals.begin(), vals.end());
      (void)ort->CreateTensorWithDataAsOrtValue(
        memory_info, f_buf[i].data(), f_buf[i].size() * sizeof(float),
        dims.data(), dims.size(), et, &in_tensors[i]);
    } else if (et == ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64) {
      i64_buf[i].assign(vals.begin(), vals.end());
      (void)ort->CreateTensorWithDataAsOrtValue(
        memory_info, i64_buf[i].data(), i64_buf[i].size() * sizeof(int64_t),
        dims.data(), dims.size(), et, &in_tensors[i]);
    } else if (et == ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32) {
      i32_buf[i].assign(vals.begin(), vals.end());
      (void)ort->CreateTensorWithDataAsOrtValue(
        memory_info, i32_buf[i].data(), i32_buf[i].size() * sizeof(int32_t),
        dims.data(), dims.size(), et, &in_tensors[i]);
    } else {
      Rcpp::stop("Extra input '%s' has unsupported ONNX element type %s "
                 "(float, int32 and int64 are supported).", nm, onnx_type_name(et));
    }
    if (in_tensors[i] == NULL) Rcpp::stop("Could not create the tensor for input '%s'.", nm);
  }

  std::vector<const OrtValue*> in_const(n_in, NULL);
  for (int i = 0; i < n_in; ++i) in_const[i] = in_tensors[i];

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  const size_t n_out = out_names.size();
  std::vector<OrtValue*> out_tensors(n_out, NULL);
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), in_const.data(),
    (size_t)n_in, out_names.data(), n_out, out_tensors.data()
  );
  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    for (OrtValue* v : in_tensors) if (v) ort->ReleaseValue(v);
    for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);
    Rcpp::stop("Panoptic segmentation run failed: " + msg);
  }

  // ---- outputs ------------------------------------------------------------
  // Panoptic exports come in three contracts:
  //   queries : [1,Q,C+1] class logits + [1,Q,h,w] mask logits (Mask2Former/OneFormer)
  //   dense   : a single [1,C,H,W] semantic logits tensor (no queries)
  //   postproc: int classes [1,Q] + float scores [1,Q] + bool/uint8 masks [1,Q,h,w]
  // The contract is detected from the output ranks/types, so a model that follows
  // none of them fails with a message listing what the graph actually produced.
  struct OutDesc {
    ONNXTensorElementDataType type;
    size_t nd;
    std::vector<int64_t> dims;
    void* data;
  };
  std::vector<OutDesc> outs(n_out);
  for (size_t i = 0; i < n_out; ++i) {
    OrtTensorTypeAndShapeInfo* si = NULL;
    (void)ort->GetTensorTypeAndShape(out_tensors[i], &si);
    (void)ort->GetTensorElementType(si, &outs[i].type);
    size_t nd = 0;
    (void)ort->GetDimensionsCount(si, &nd);
    outs[i].nd = nd;
    outs[i].dims.assign(nd, 0);
    (void)ort->GetDimensions(si, outs[i].dims.data(), nd);
    ort->ReleaseTensorTypeAndShapeInfo(si);
    outs[i].data = NULL;
    (void)ort->GetTensorMutableData(out_tensors[i], &outs[i].data);
  }

  auto is_float_t = [](ONNXTensorElementDataType t) {
    return t == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT || t == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16;
  };
  auto is_int_t = [](ONNXTensorElementDataType t) {
    return t == ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64 || t == ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32;
  };
  auto n_elem = [](const OutDesc& o) {
    size_t n = 1;
    for (size_t k = 0; k < o.nd; ++k) n *= (size_t)std::max<int64_t>(o.dims[k], 1);
    return n;
  };
  auto as_float = [&](const OutDesc& o) {
    std::vector<float> v(n_elem(o));
    const size_t n = v.size();
    const void* p = o.data;
    switch (o.type) {
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT:
        if (n) std::memcpy(v.data(), p, n * sizeof(float));
        break;
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16:
        for (size_t i = 0; i < n; ++i) v[i] = half_to_float(((const uint16_t*)p)[i]);
        break;
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_DOUBLE:
        for (size_t i = 0; i < n; ++i) v[i] = (float)((const double*)p)[i];
        break;
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64:
        for (size_t i = 0; i < n; ++i) v[i] = (float)((const int64_t*)p)[i];
        break;
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32:
        for (size_t i = 0; i < n; ++i) v[i] = (float)((const int32_t*)p)[i];
        break;
      default:  // uint8 / bool
        for (size_t i = 0; i < n; ++i) v[i] = (float)((const uint8_t*)p)[i];
        break;
    }
    return v;
  };
  auto as_int = [](const OutDesc& o, size_t i) -> long long {
    switch (o.type) {
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64: return ((const int64_t*)o.data)[i];
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32: return ((const int32_t*)o.data)[i];
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_UINT8: return ((const uint8_t*)o.data)[i];
      case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT: return (long long)std::llround(((const float*)o.data)[i]);
      default: return (long long)((const uint16_t*)o.data)[i];
    }
  };

  int cls_i = -1, msk_i = -1, dense_i = -1, classes_i = -1, scores_i = -1;
  for (size_t i = 0; i < n_out; ++i) {
    if (is_float_t(outs[i].type) && outs[i].nd == 3 && outs[i].dims[2] >= 2 && cls_i < 0) {
      cls_i = (int)i;
    }
  }
  if (cls_i >= 0) {
    const int Qc = (int)outs[cls_i].dims[1];
    for (size_t i = 0; i < n_out; ++i) {
      if (outs[i].nd != 4 || (int)outs[i].dims[1] != Qc) continue;
      if (msk_i < 0 || outs[i].type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) msk_i = (int)i;
    }
  } else {
    for (size_t i = 0; i < n_out; ++i) {
      if (classes_i < 0 && is_int_t(outs[i].type) && outs[i].nd <= 2) classes_i = (int)i;
    }
    if (classes_i >= 0) {
      const size_t Qn = n_elem(outs[classes_i]);
      for (size_t i = 0; i < n_out; ++i) {
        if (i == (size_t)classes_i) continue;
        if (outs[i].nd == 4 && (size_t)std::max<int64_t>(outs[i].dims[1], 1) == Qn && msk_i < 0) {
          msk_i = (int)i;
        } else if (scores_i < 0 && is_float_t(outs[i].type) && n_elem(outs[i]) == Qn) {
          scores_i = (int)i;
        }
      }
      if (msk_i < 0) classes_i = -1;
    }
    if (classes_i < 0) {
      for (size_t i = 0; i < n_out; ++i) {
        if (outs[i].nd == 4 &&
            (dense_i < 0 || outs[i].type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)) {
          dense_i = (int)i;
        }
      }
    }
  }

  // Output pixel -> mask-grid coordinate (letterbox and pad offset undone): the output
  // image maps to [0, valid) at `off` pixels of the W x H input canvas, which maps to
  // the grid. Works for square and non-square canvases and for both pad modes.
  auto build_axis = [](int n_out_px, int n_valid, int n_in, int n_grid, int off,
                       std::vector<int>& i0, std::vector<int>& i1, std::vector<float>& w) {
    i0.resize(n_out_px); i1.resize(n_out_px); w.resize(n_out_px);
    const double s = (double)n_valid / (double)n_out_px;
    const double g = (double)n_grid / (double)n_in;
    for (int o = 0; o < n_out_px; ++o) {
      double src = ((o + 0.5) * s + off) * g - 0.5;
      if (src < 0) src = 0;
      int a = (int)std::floor(src);
      if (a > n_grid - 1) a = n_grid - 1;
      int b = std::min(a + 1, n_grid - 1);
      i0[o] = a; i1[o] = b; w[o] = (float)(src - a);
    }
  };
  auto thing_flag = [&](int c) {
    for (int i = 0; i < (int)thing_ids.size(); ++i) if (thing_ids[i] == c) return true;
    return false;
  };

  // Shared tail: per-segment stats from the id map, empty segments dropped, ids remapped.
  auto finish = [&](std::vector<int>& ids, const std::vector<int>& seg_class,
                    const std::vector<float>& seg_score,
                    int n_queries, int n_kept, const char* mode) -> Rcpp::List {
    const int NS = (int)seg_class.size();
    const int imax = std::numeric_limits<int>::max();
    std::vector<int> area(NS, 0), bx0(NS, imax), by0(NS, imax), bx1(NS, -1), by1(NS, -1);
    std::vector<double> sumx(NS, 0.0), sumy(NS, 0.0);
    const size_t npx = (size_t)orig_w * orig_h;
    for (int oy = 0; oy < orig_h; ++oy) {
      for (int ox = 0; ox < orig_w; ++ox) {
        const int id = ids[(size_t)oy * orig_w + ox];
        if (id <= 0 || id > NS) continue;
        const int s = id - 1;
        area[s]++;
        sumx[s] += ox;
        sumy[s] += oy;
        if (ox < bx0[s]) bx0[s] = ox;
        if (ox > bx1[s]) bx1[s] = ox;
        if (oy < by0[s]) by0[s] = oy;
        if (oy > by1[s]) by1[s] = oy;
      }
    }
    std::vector<int> remap((size_t)NS + 1, 0);
    int ns = 0;
    for (int s = 0; s < NS; ++s) if (area[s] > 0) remap[s + 1] = ++ns;
    if (ns != NS) {
      for (size_t i = 0; i < npx; ++i) {
        const int id = ids[i];
        ids[i] = (id > 0 && id <= NS) ? remap[id] : 0;
      }
    }

    Rcpp::IntegerMatrix pan(orig_w, orig_h);
    int* pan_ptr = INTEGER(pan);
    for (size_t i = 0; i < npx; ++i) pan_ptr[i] = ids[i];

    Rcpp::IntegerVector r_id(ns), r_cls(ns), r_area(ns), r_x0(ns), r_y0(ns), r_x1(ns), r_y1(ns);
    Rcpp::LogicalVector r_thing(ns);
    Rcpp::NumericVector r_score(ns), r_cx(ns), r_cy(ns);
    int j = 0;
    for (int s = 0; s < NS; ++s) {
      if (area[s] <= 0) continue;
      const int c = seg_class[s];
      r_id[j] = j + 1;
      r_cls[j] = c;
      r_thing[j] = thing_flag(c);
      r_score[j] = seg_score[s];
      r_area[j] = area[s];
      r_cx[j] = sumx[s] / area[s] + 1.0;
      r_cy[j] = sumy[s] / area[s] + 1.0;
      // 1-based pixel coordinates, as in the other pliman DL outputs
      r_x0[j] = bx0[s] + 1;
      r_y0[j] = by0[s] + 1;
      r_x1[j] = bx1[s] + 1;
      r_y1[j] = by1[s] + 1;
      j++;
    }
    Rcpp::DataFrame segs = Rcpp::DataFrame::create(
      Rcpp::_["id"] = r_id, Rcpp::_["class_id"] = r_cls, Rcpp::_["is_thing"] = r_thing,
      Rcpp::_["score"] = r_score, Rcpp::_["area"] = r_area,
      Rcpp::_["xmin"] = r_x0, Rcpp::_["ymin"] = r_y0, Rcpp::_["xmax"] = r_x1, Rcpp::_["ymax"] = r_y1,
      Rcpp::_["cx"] = r_cx, Rcpp::_["cy"] = r_cy);
    return Rcpp::List::create(Rcpp::_["panoptic"] = pan, Rcpp::_["segments"] = segs,
                              Rcpp::_["n_queries"] = n_queries, Rcpp::_["n_kept"] = n_kept,
                              Rcpp::_["mode"] = mode);
  };

  if (dense_i >= 0) {
    // ---- dense semantic logits [1, C, gh, gw] ------------------------------
    const OutDesc& d = outs[dense_i];
    const int C = (int)d.dims[1];
    const int gh = (int)d.dims[2];
    const int gw = (int)d.dims[3];
    if (C < 1 || gh < 1 || gw < 1) {
      for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);
      Rcpp::stop("The dense semantic output has an invalid shape.");
    }
    std::vector<float> buf;
    const float* df;
    if (d.type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) {
      df = (const float*)d.data;
    } else {
      buf = as_float(d);
      df = buf.data();
    }

    std::vector<int> x0, x1, y0, y1;
    std::vector<float> wx, wy;
    build_axis(orig_w, valid_w, in_w, gw, off_x, x0, x1, wx);
    build_axis(orig_h, valid_h, in_h, gh, off_y, y0, y1, wy);

    std::vector<int> ids((size_t)orig_w * orig_h, 0);
    std::vector<double> sum_prob(C, 0.0);
    std::vector<long long> cnt(C, 0);
    std::vector<float> logits(C);
    for (int oy = 0; oy < orig_h; ++oy) {
      const size_t r0 = (size_t)y0[oy] * gw, r1 = (size_t)y1[oy] * gw;
      const float fy = wy[oy];
      for (int ox = 0; ox < orig_w; ++ox) {
        const int a = x0[ox], b = x1[ox];
        const float fx = wx[ox];
        const float w00 = (1 - fy) * (1 - fx), w01 = (1 - fy) * fx;
        const float w10 = fy * (1 - fx), w11 = fy * fx;
        float mx = -INFINITY;
        int best = 0;
        for (int c = 0; c < C; ++c) {
          const float* p = df + (size_t)c * gh * gw;
          const float v = w00 * p[r0 + a] + w01 * p[r0 + b] + w10 * p[r1 + a] + w11 * p[r1 + b];
          logits[c] = v;
          if (v > mx) { mx = v; best = c; }
        }
        double den = 0.0;
        for (int c = 0; c < C; ++c) den += std::exp((double)(logits[c] - mx));
        ids[(size_t)oy * orig_w + ox] = best + 1;
        sum_prob[best] += 1.0 / den;
        cnt[best]++;
      }
    }
    std::vector<int> seg_class(C);
    std::vector<float> seg_score(C);
    for (int c = 0; c < C; ++c) {
      seg_class[c] = c;
      seg_score[c] = cnt[c] > 0 ? (float)(sum_prob[c] / (double)cnt[c]) : 0.0f;
    }
    for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);
    return finish(ids, seg_class, seg_score, C, C, "dense");
  }

  if (classes_i >= 0) {
    // ---- post-processed outputs: classes, scores, binary masks --------------
    const OutDesc& cd = outs[classes_i];
    const OutDesc& md = outs[msk_i];
    const int Q = (int)n_elem(cd);
    const int gh = (int)md.dims[2];
    const int gw = (int)md.dims[3];
    std::vector<float> msk_buf;
    const float* mp;
    if (md.type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) {
      mp = (const float*)md.data;
    } else {
      msk_buf = as_float(md);
      mp = msk_buf.data();
    }
    std::vector<float> scores;
    if (scores_i >= 0) scores = as_float(outs[scores_i]);
    const bool direct = (gw == orig_w && gh == orig_h);

    std::vector<int> x0, x1, y0, y1;
    std::vector<float> wx, wy;
    if (!direct) {
      build_axis(orig_w, valid_w, in_w, gw, off_x, x0, x1, wx);
      build_axis(orig_h, valid_h, in_h, gh, off_y, y0, y1, wy);
    }

    std::vector<int> keep_q, keep_cls;
    std::vector<float> keep_score;
    for (int q = 0; q < Q; ++q) {
      const long long c = as_int(cd, (size_t)q);
      const float sc = scores.empty() ? 1.0f : scores[(size_t)q];
      if (c < 0 || sc <= (float)score_threshold) continue;
      keep_q.push_back(q);
      keep_cls.push_back((int)c);
      keep_score.push_back(sc);
    }
    const int K = (int)keep_q.size();

    // stuff class -> segment id (fusion), same rule as the query contract
    std::vector<int> k2id(K, 0);
    std::map<int, int> stuff_seg;
    std::vector<int> seg_class;
    std::vector<float> seg_score;
    for (int k = 0; k < K; ++k) {
      const int c = keep_cls[k];
      if (fuse_stuff && !thing_flag(c)) {
        auto it = stuff_seg.find(c);
        if (it != stuff_seg.end()) {
          k2id[k] = it->second;
          seg_score[it->second - 1] = std::max(seg_score[it->second - 1], keep_score[k]);
          continue;
        }
      }
      seg_class.push_back(c);
      seg_score.push_back(keep_score[k]);
      k2id[k] = (int)seg_class.size();
      if (fuse_stuff && !thing_flag(c)) stuff_seg[c] = k2id[k];
    }

    std::vector<int> ids((size_t)orig_w * orig_h, 0);
    for (int oy = 0; oy < orig_h; ++oy) {
      const size_t r0 = direct ? (size_t)oy * gw : (size_t)y0[oy] * gw;
      const size_t r1 = direct ? r0 : (size_t)y1[oy] * gw;
      const float fy = direct ? 0.0f : wy[oy];
      for (int ox = 0; ox < orig_w; ++ox) {
        const int a = direct ? ox : x0[ox], b = direct ? ox : x1[ox];
        const float fx = direct ? 0.0f : wx[ox];
        const float w00 = (1 - fy) * (1 - fx), w01 = (1 - fy) * fx;
        const float w10 = fy * (1 - fx), w11 = fy * fx;
        float best = -1.0f;
        int bk = -1;
        for (int k = 0; k < K; ++k) {
          const float* p = mp + (size_t)keep_q[k] * gh * gw;
          const float v = w00 * p[r0 + a] + w01 * p[r0 + b] + w10 * p[r1 + a] + w11 * p[r1 + b];
          if (v > 0.5f && keep_score[k] > best) {
            best = keep_score[k];
            bk = k;
          }
        }
        if (bk >= 0) ids[(size_t)oy * orig_w + ox] = k2id[bk];
      }
    }
    for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);
    return finish(ids, seg_class, seg_score, Q, K, "postprocessed");
  }

  if (cls_i < 0 || msk_i < 0) {
    std::string found;
    for (size_t i = 0; i < n_out; ++i) {
      if (i) found += "; ";
      found += out_names_str[i] + " [";
      for (size_t k = 0; k < outs[i].nd; ++k) {
        if (k) found += ", ";
        found += std::to_string((long long)outs[i].dims[k]);
      }
      found += "] " + onnx_type_name(outs[i].type);
    }
    for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);
    Rcpp::stop("Unsupported panoptic outputs: expected [1,Q,C+1] class logits + "
               "[1,Q,h,w] mask logits, a single dense [1,C,H,W] tensor, or "
               "classes/scores/binary masks. Found: %s.", found.c_str());
  }

  // ---- query contract: [1,Q,C+1] logits + [1,Q,h,w] mask logits -------------
  const OutDesc& cdo = outs[cls_i];
  const OutDesc& mdo = outs[msk_i];
  const int Q = (int)cdo.dims[1];
  const int C1 = (int)cdo.dims[2];          // classes + "no object"
  const int mh = (int)mdo.dims[2];
  const int mw = (int)mdo.dims[3];
  const size_t mplane = (size_t)mh * mw;
  // float outputs are read in place (no copy of the [Q, h, w] mask tensor); the
  // outputs stay alive until the kept queries are copied below.
  std::vector<float> cls_buf, msk_buf;
  if (cdo.type != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) cls_buf = as_float(cdo);
  if (mdo.type != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) msk_buf = as_float(mdo);
  const float* cls_data = (cdo.type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)
                            ? (const float*)cdo.data : cls_buf.data();
  const float* msk_data = (mdo.type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT)
                            ? (const float*)mdo.data : msk_buf.data();

  // 1. Softmax + query filtering
  std::vector<int> keep_q, keep_label;
  std::vector<float> keep_score;
  for (int q = 0; q < Q; ++q) {
    const float* row = cls_data + (size_t)q * C1;
    float mx = row[0];
    int best = 0;
    for (int c = 1; c < C1; ++c) if (row[c] > mx) { mx = row[c]; best = c; }
    double den = 0.0;
    for (int c = 0; c < C1; ++c) den += std::exp((double)(row[c] - mx));
    double sc = 1.0 / den;
    if (best != C1 - 1 && sc > score_threshold) {
      keep_q.push_back(q);
      keep_label.push_back(best);
      keep_score.push_back((float)sc);
    }
  }
  const int K = (int)keep_q.size();
  if (K == 0) {
    for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);
    std::vector<int> ids((size_t)orig_w * orig_h, 0);
    return finish(ids, std::vector<int>(), std::vector<float>(), Q, 0, "queries");
  }

  // Contiguous copy of the kept mask logits [K, mh, mw]
  std::vector<float> kmask((size_t)K * mplane);
  for (int k = 0; k < K; ++k) {
    std::memcpy(kmask.data() + (size_t)k * mplane, msk_data + (size_t)keep_q[k] * mplane,
                mplane * sizeof(float));
  }
  for (OrtValue* v : out_tensors) if (v) ort->ReleaseValue(v);

  std::vector<int> x0, x1, y0, y1;
  std::vector<float> wx, wy;
  build_axis(orig_w, valid_w, in_w, mw, off_x, x0, x1, wx);
  build_axis(orig_h, valid_h, in_h, mh, off_y, y0, y1, wy);

  // 2. Per-pixel argmax over kept queries + per-query "own" area (sigmoid >= thr)
  const double mt = std::min(std::max(mask_threshold, 1e-6), 1.0 - 1e-6);
  const float logit_thr = (float)std::log(mt / (1.0 - mt));
  const size_t npx = (size_t)orig_w * orig_h;
  std::vector<uint16_t> owner(npx);
  std::vector<long long> own_area(K, 0), won_area(K, 0);

#ifdef _OPENMP
  int n_thr = num_threads > 0 ? num_threads : omp_get_max_threads();
#endif
  #pragma omp parallel num_threads(n_thr) if(npx * (size_t)K > 200000)
  {
    std::vector<long long> own_loc(K, 0), won_loc(K, 0);
    #pragma omp for schedule(static)
    for (int oy = 0; oy < orig_h; ++oy) {
      const size_t r0 = (size_t)y0[oy] * mw, r1 = (size_t)y1[oy] * mw;
      const float fy = wy[oy];
      for (int ox = 0; ox < orig_w; ++ox) {
        const int a = x0[ox], b = x1[ox];
        const float fx = wx[ox];
        const float w00 = (1 - fy) * (1 - fx), w01 = (1 - fy) * fx, w10 = fy * (1 - fx), w11 = fy * fx;
        float best = -1.0f;
        int bk = 0;
        for (int k = 0; k < K; ++k) {
          const float* p = kmask.data() + (size_t)k * mplane;
          const float lg = w00 * p[r0 + a] + w01 * p[r0 + b] + w10 * p[r1 + a] + w11 * p[r1 + b];
          if (lg >= logit_thr) own_loc[k]++;
          const float v = keep_score[k] / (1.0f + std::exp(-lg));
          if (v > best) { best = v; bk = k; }
        }
        owner[(size_t)oy * orig_w + ox] = (uint16_t)bk;
        won_loc[bk]++;
      }
    }
    #pragma omp critical
    {
      for (int k = 0; k < K; ++k) { own_area[k] += own_loc[k]; won_area[k] += won_loc[k]; }
    }
  }

  // 3-4. Segment validation and stuff fusion
  std::vector<int> k2id(K, 0);
  std::map<int, int> stuff_seg;               // class -> segment id
  std::vector<int> seg_class;
  std::vector<float> seg_score;
  for (int k = 0; k < K; ++k) {
    if (won_area[k] <= 0 || own_area[k] <= 0) continue;
    if ((double)won_area[k] / (double)own_area[k] <= overlap_threshold) continue;
    const int c = keep_label[k];
    if (fuse_stuff && !thing_flag(c)) {
      auto it = stuff_seg.find(c);
      if (it != stuff_seg.end()) {
        k2id[k] = it->second;
        seg_score[it->second - 1] = std::max(seg_score[it->second - 1], keep_score[k]);
        continue;
      }
    }
    seg_class.push_back(c);
    seg_score.push_back(keep_score[k]);
    k2id[k] = (int)seg_class.size();
    if (fuse_stuff && !thing_flag(c)) stuff_seg[c] = k2id[k];
  }

  std::vector<int> ids(npx, 0);
  for (size_t i = 0; i < npx; ++i) ids[i] = k2id[owner[i]];
  return finish(ids, seg_class, seg_score, Q, K, "queries");
}

// Color overlay of a label/panoptic id map on an RGB image (W x H x 3, x-first).
//   ids      : integer matrix W x H, 0 = void (left untouched)
//   cols     : (max_id) x 3 matrix of RGB in [0, 1]; row i colors id i
//   alpha    : opacity of the fill
//   border   : RGB in [0, 1] (length 3) or empty for no border
//   border_w : border half-width in pixels; a pixel is a border pixel when an id
//              different from its own is found within ceil(border_w) pixels
//              (4-neighbour). 0 = no border; 0 < border_w < 1 draws a 1-pixel border
//              with opacity border_w (a thinner-looking line).
// The image may be 0-1 or 0-255 (detected from `scale`).
// [[Rcpp::export]]
Rcpp::NumericVector panoptic_overlay_cpp(Rcpp::NumericVector img,
                                         Rcpp::IntegerMatrix ids,
                                         Rcpp::NumericMatrix cols,
                                         double alpha = 0.6,
                                         Rcpp::NumericVector border = Rcpp::NumericVector::create(),
                                         double border_w = 1.0,
                                         double scale = 1.0) {
  Rcpp::IntegerVector d = img.attr("dim");
  const int W = d[0], H = d[1];
  const int nch = d.size() >= 3 ? d[2] : 1;
  if (ids.nrow() != W || ids.ncol() != H) Rcpp::stop("panoptic_overlay_cpp: ids must be W x H.");
  const size_t plane = (size_t)W * H;
  const int ncol = cols.nrow();
  const bool draw_border = border.size() >= 3 && border_w > 0;
  const int bw_px = draw_border ? std::max(1, (int)std::ceil(border_w - 1e-9)) : 0;
  const double b_alpha = draw_border ? std::min(1.0, border_w) : 0.0;
  const double inv = scale > 0 ? 1.0 / scale : 1.0;
  Rcpp::NumericVector out(Rcpp::no_init((R_xlen_t)plane * 3));
  out.attr("dim") = Rcpp::IntegerVector::create(W, H, 3);
  const int* id = INTEGER(ids);
  const double* src = REAL(img);
  double* dst = REAL(out);
  #pragma omp parallel for schedule(static) if(plane > 250000)
  for (int y = 0; y < H; ++y) {
    for (int x = 0; x < W; ++x) {
      const size_t i = (size_t)y * W + x;
      const int v = id[i];
      bool is_border = false;
      if (draw_border) {
        for (int r = 1; r <= bw_px && !is_border; ++r) {
          if ((x - r >= 0 && id[i - r] != v) || (x + r < W && id[i + r] != v) ||
              (y - r >= 0 && id[i - (size_t)r * W] != v) || (y + r < H && id[i + (size_t)r * W] != v)) {
            is_border = true;
          }
        }
      }
      for (int c = 0; c < 3; ++c) {
        const double base = src[(size_t)(nch >= 3 ? c : 0) * plane + i] * inv;
        double o = base;
        if (v > 0 && v <= ncol) {
          o = (1.0 - alpha) * base + alpha * cols(v - 1, c);
        }
        if (is_border) {
          o = (1.0 - b_alpha) * o + b_alpha * border[c];
        }
        dst[(size_t)c * plane + i] = o;
      }
    }
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::List run_dinov2_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    int patch_size = 14,
    bool return_pca = true,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int64_t in_shape[4] = {1, 3, in_h, in_w};
  size_t total_floats = (size_t)(3 * in_h * in_w);
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);
OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, input_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("DINOv2 run failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensor, &shape_info);
  size_t num_dims = 0;
  (void)ort->GetDimensionsCount(shape_info, &num_dims);
  std::vector<int64_t> dims(num_dims);
  (void)ort->GetDimensions(shape_info, dims.data(), num_dims);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info);

  int total_tokens = (num_dims >= 2) ? (int)dims[1] : 0;
  int embed_dim = (num_dims >= 3) ? (int)dims[2] : 0;
  int wp = in_w / patch_size;
  int hp = in_h / patch_size;
  int num_patches = wp * hp;

  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  int cls_idx = 0;
  int patch_start_idx = (total_tokens > num_patches) ? 1 : 0;

  Rcpp::NumericVector cls_vec(embed_dim);
  if (total_tokens > 0 && embed_dim > 0) {
    for (int c = 0; c < embed_dim; ++c) {
      cls_vec[c] = out_data[(size_t)cls_idx * embed_dim + c];
    }
  }

  Rcpp::NumericMatrix r_mat(wp, hp);
  Rcpp::NumericMatrix g_mat(wp, hp);
  Rcpp::NumericMatrix b_mat(wp, hp);

  if (return_pca && num_patches > 3 && embed_dim >= 3 && out_data != NULL) {
    arma::mat X(num_patches, embed_dim);
    for (int p = 0; p < num_patches; ++p) {
      size_t tok_offset = (size_t)(patch_start_idx + p) * embed_dim;
      for (int c = 0; c < embed_dim; ++c) {
        X(p, c) = out_data[tok_offset + c];
      }
    }

    arma::rowvec mean_x = arma::mean(X, 0);
    X.each_row() -= mean_x;

    arma::mat U;
    arma::vec s;
    arma::mat V;
    arma::svd_econ(U, s, V, X);

    arma::mat P = X * V.cols(0, 2);

    for (int comp = 0; comp < 3; ++comp) {
      double min_val = P.col(comp).min();
      double max_val = P.col(comp).max();
      double range = (max_val > min_val) ? (max_val - min_val) : 1.0;
      for (int p = 0; p < num_patches; ++p) {
        double norm_val = (P(p, comp) - min_val) / range;
        int py = p / wp;
        int px = p % wp;
        if (comp == 0) r_mat(px, py) = norm_val;
        else if (comp == 1) g_mat(px, py) = norm_val;
        else if (comp == 2) b_mat(px, py) = norm_val;
      }
    }
  }

  ort->ReleaseValue(out_tensor);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return Rcpp::List::create(
    Rcpp::Named("cls_token") = cls_vec,
    Rcpp::Named("pca_r") = r_mat,
    Rcpp::Named("pca_g") = g_mat,
    Rcpp::Named("pca_b") = b_mat,
    Rcpp::Named("num_patches") = num_patches,
    Rcpp::Named("embed_dim") = embed_dim,
    Rcpp::Named("wp") = wp,
    Rcpp::Named("hp") = hp
  );
}

// Inventory of a panoptic model's inputs: which one is the image and which extra
// tensors must be supplied (e.g. OneFormer `task_tokens`). Used by the R layer to
// fail with a clear message instead of a raw ONNX Runtime "Missing Input" error.
// [[Rcpp::export]]
Rcpp::List get_onnx_model_inputs_cpp(std::string model_path, std::string lib_path = "",
                                     int num_threads = 0, bool use_gpu = false,
                                     int device_id = -1) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  const SessionMeta* m = cs.meta;

  std::vector<std::string> names;
  std::vector<ONNXTensorElementDataType> types;
  std::vector<std::vector<int64_t> > dims;
  if (m != NULL) {
    names = m->in_names_str;
    types = m->in_types;
    dims = m->in_dims;
  } else {
    std::vector<const char*> in_ptrs, out_ptrs;
    std::vector<std::string> out_names_str;
    get_session_io_names(ort, cs.session, names, in_ptrs, out_names_str, out_ptrs);
  }
  SessionMeta tmp;
  if (m == NULL) tmp.in_names_str = names;
  const int img_idx = panoptic_image_input_index(m != NULL ? *m : tmp, names);

  Rcpp::List out_dims(names.size());
  Rcpp::CharacterVector out_types((int)names.size());
  Rcpp::CharacterVector out_extra;
  Rcpp::IntegerVector img_dims;
  std::string img_type = "";
  for (size_t i = 0; i < names.size(); ++i) {
    std::vector<int64_t> d;
    if (i < dims.size()) d = dims[i];
    Rcpp::IntegerVector dv((int)d.size());
    for (size_t k = 0; k < d.size(); ++k) dv[(int)k] = (int)d[k];
    out_dims[(int)i] = dv;
    const std::string tp = onnx_type_name(i < types.size() ? types[i] : ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT);
    out_types[(int)i] = tp;
    if ((int)i != img_idx) {
      out_extra.push_back(names[i]);
    } else {
      img_dims = dv;
      img_type = tp;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("names") = Rcpp::wrap(names),
    Rcpp::Named("dims") = out_dims,
    Rcpp::Named("types") = out_types,
    Rcpp::Named("image_input") = names.empty() ? "" : names[img_idx],
    Rcpp::Named("image_dims") = img_dims,
    Rcpp::Named("image_type") = img_type,
    Rcpp::Named("extra_inputs") = out_extra,
    Rcpp::Named("n_inputs") = (int)names.size()
  );
}

// [[Rcpp::export]]
Rcpp::List get_onnx_model_io_shape_cpp(std::string model_path, std::string lib_path = "", int num_threads = 0, bool use_gpu = true, int device_id = -1) {
  try {
    int64_t cur_mtime = 0, cur_size = 0;
    get_file_stat(model_path, cur_mtime, cur_size);

    auto it_sh = g_io_shape_cache.find(model_path);
    if (it_sh != g_io_shape_cache.end() && cur_mtime != 0 &&
        it_sh->second.file_mtime == cur_mtime && it_sh->second.file_size == cur_size) {
      return Rcpp::List::create(
        Rcpp::Named("dynamic") = it_sh->second.dynamic,
        Rcpp::Named("expected_w") = it_sh->second.expected_w,
        Rcpp::Named("expected_h") = it_sh->second.expected_h,
        Rcpp::Named("batch_dynamic") = it_sh->second.batch_dynamic
      );
    }

    const OrtApi* ort = get_ort_api(lib_path);
    OrtSession* session = NULL;

    // Reuse any already-cached session for this model_path without evicting it!
    std::string prefix = model_path + "_th_";
    for (const auto& pair : g_session_cache) {
      if (pair.first.rfind(prefix, 0) == 0 && pair.second.session != NULL) {
        if (cur_mtime == 0 || (pair.second.file_mtime == cur_mtime && pair.second.file_size == cur_size)) {
          session = pair.second.session;
          break;
        }
      }
    }

    if (session == NULL) {
      CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
      session = cs.session;
    }

    // Session creation fills g_io_shape_cache from the cached session metadata.
    auto it_sh2 = g_io_shape_cache.find(model_path);
    if (it_sh2 != g_io_shape_cache.end()) {
      return Rcpp::List::create(
        Rcpp::Named("dynamic") = it_sh2->second.dynamic,
        Rcpp::Named("expected_w") = it_sh2->second.expected_w,
        Rcpp::Named("expected_h") = it_sh2->second.expected_h,
        Rcpp::Named("batch_dynamic") = it_sh2->second.batch_dynamic
      );
    }

    OrtTypeInfo* type_info = NULL;
    if (ort->SessionGetInputTypeInfo(session, 0, &type_info) != NULL || type_info == NULL) {
      return Rcpp::List::create(
        Rcpp::Named("dynamic") = true,
        Rcpp::Named("expected_w") = 640,
        Rcpp::Named("expected_h") = 640
      );
    }

    const OrtTensorTypeAndShapeInfo* tensor_info = NULL;
    if (ort->CastTypeInfoToTensorInfo(type_info, &tensor_info) != NULL || tensor_info == NULL) {
      ort->ReleaseTypeInfo(type_info);
      return Rcpp::List::create(
        Rcpp::Named("dynamic") = true,
        Rcpp::Named("expected_w") = 640,
        Rcpp::Named("expected_h") = 640
      );
    }

    size_t num_dims = 0;
    (void)ort->GetDimensionsCount(tensor_info, &num_dims);
    std::vector<int64_t> dims(num_dims);
    (void)ort->GetDimensions(tensor_info, dims.data(), num_dims);
    ort->ReleaseTypeInfo(type_info);

    bool is_dyn = true;
    int exp_h = 640, exp_w = 640;
    if (num_dims >= 4) {
      if (dims[2] > 0 && dims[3] > 0) {
        is_dyn = false;
        exp_h = (int)dims[2];
        exp_w = (int)dims[3];
      }
    }

    CachedIOShape csh;
    csh.dynamic = is_dyn;
    csh.expected_w = exp_w;
    csh.expected_h = exp_h;
    csh.file_mtime = cur_mtime;
    csh.file_size = cur_size;
    g_io_shape_cache[model_path] = csh;

    return Rcpp::List::create(
      Rcpp::Named("dynamic") = is_dyn,
      Rcpp::Named("expected_w") = exp_w,
      Rcpp::Named("expected_h") = exp_h
    );
  } catch (...) {
    return Rcpp::List::create(
      Rcpp::Named("dynamic") = true,
      Rcpp::Named("expected_w") = 640,
      Rcpp::Named("expected_h") = 640
    );
  }
}

struct YoloHorizWeight {
  int x0;
  int x1_idx;
  float dx0;
  float dx1;
};

struct YoloPreprocCache {
  int orig_w = 0;
  int orig_h = 0;
  int target_size = 0;
  float gain = 0.0f;
  int new_w = 0;
  int new_h = 0;
  float pad_x = 0.0f;
  float pad_y = 0.0f;
  int x1 = 0;
  int y1 = 0;
  std::vector<YoloHorizWeight> hw;
};
static YoloPreprocCache g_yolo_preproc_cache;

static inline void invalidate_yolo_preproc_cache() {
  g_yolo_preproc_cache.orig_w = 0;
}

static void preprocess_yolo_to_float_vec(
    SEXP img_data,
    int target_size,
    std::vector<float>& out_float,
    int& orig_w,
    int& orig_h,
    double& out_gain,
    double& out_pad_x,
    double& out_pad_y
) {
  SEXP dim_attr = Rf_getAttrib(img_data, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 2) {
    Rcpp::stop("img_data must be a 2D or 3D array/matrix");
  }

  int num_dims = Rf_length(dim_attr);
  int* dims_ptr = INTEGER(dim_attr);
  int nch = 1;
  bool is_ch_first = false;

  if (num_dims == 2) {
    orig_w = dims_ptr[0];
    orig_h = dims_ptr[1];
    nch = 1;
  } else {
    if (dims_ptr[0] == 3) {
      is_ch_first = true;
      nch = 3;
      orig_w = dims_ptr[1];
      orig_h = dims_ptr[2];
    } else {
      is_ch_first = false;
      orig_w = dims_ptr[0];
      orig_h = dims_ptr[1];
      nch = dims_ptr[2];
    }
  }

  bool is_raw_data = (TYPEOF(img_data) == RAWSXP);
  const Rbyte* raw_ptr = is_raw_data ? RAW(img_data) : NULL;
  const double* dbl_ptr = !is_raw_data ? REAL(img_data) : NULL;

  float val_scale = 1.0f;
  if (is_raw_data) {
    val_scale = 1.0f / 255.0f;
  } else {
    size_t check_len = std::min((size_t)1000, (size_t)Rf_length(img_data));
    double max_sample = 0.0;
    for (size_t i = 0; i < check_len; ++i) {
      if (dbl_ptr[i] > max_sample) max_sample = dbl_ptr[i];
    }
    if (max_sample > 1.5) val_scale = 1.0f / 255.0f;
  }

  float gain;
  int new_w, new_h, x1, y1;
  float pad_x, pad_y;

  size_t plane_size = (size_t)target_size * target_size;
  size_t total_floats = 3 * plane_size;

  if (g_yolo_preproc_cache.orig_w == orig_w && g_yolo_preproc_cache.orig_h == orig_h &&
      g_yolo_preproc_cache.target_size == target_size && out_float.size() == total_floats) {
    gain = g_yolo_preproc_cache.gain;
    new_w = g_yolo_preproc_cache.new_w;
    new_h = g_yolo_preproc_cache.new_h;
    pad_x = g_yolo_preproc_cache.pad_x;
    pad_y = g_yolo_preproc_cache.pad_y;
    x1 = g_yolo_preproc_cache.x1;
    y1 = g_yolo_preproc_cache.y1;
  } else {
    gain = std::min((float)target_size / (float)orig_w, (float)target_size / (float)orig_h);
    new_w = std::max(1, (int)std::round(orig_w * gain));
    new_h = std::max(1, (int)std::round(orig_h * gain));
    pad_x = ((float)target_size - (float)new_w) / 2.0f;
    pad_y = ((float)target_size - (float)new_h) / 2.0f;
    x1 = (int)std::floor(pad_x);
    y1 = (int)std::floor(pad_y);

    g_yolo_preproc_cache.orig_w = orig_w;
    g_yolo_preproc_cache.orig_h = orig_h;
    g_yolo_preproc_cache.target_size = target_size;
    g_yolo_preproc_cache.gain = gain;
    g_yolo_preproc_cache.new_w = new_w;
    g_yolo_preproc_cache.new_h = new_h;
    g_yolo_preproc_cache.pad_x = pad_x;
    g_yolo_preproc_cache.pad_y = pad_y;
    g_yolo_preproc_cache.x1 = x1;
    g_yolo_preproc_cache.y1 = y1;

    g_yolo_preproc_cache.hw.resize(new_w);
    for (int x = 0; x < new_w; ++x) {
      float src_x = ((float)x + 0.5f) / gain - 0.5f;
      if (src_x < 0.0f) src_x = 0.0f;
      if (src_x > (float)(orig_w - 1)) src_x = (float)(orig_w - 1);
      int x0 = (int)std::floor(src_x);
      int x1_idx = std::min(x0 + 1, orig_w - 1);
      float dx = src_x - (float)x0;
      g_yolo_preproc_cache.hw[x].x0 = x0;
      g_yolo_preproc_cache.hw[x].x1_idx = x1_idx;
      g_yolo_preproc_cache.hw[x].dx0 = 1.0f - dx;
      g_yolo_preproc_cache.hw[x].dx1 = dx;
    }

    out_float.assign(total_floats, 114.0f / 255.0f);
  }

  out_gain = (double)gain;
  out_pad_x = (double)pad_x;
  out_pad_y = (double)pad_y;

  float* out_ptr = out_float.data();
  const auto& hw = g_yolo_preproc_cache.hw;

  if (is_raw_data && is_ch_first) {
    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(orig_h - 1)) src_y = (float)(orig_h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, orig_h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;
      size_t row_stride = (size_t)3 * orig_w;
      const Rbyte* row0 = raw_ptr + (size_t)y0 * row_stride;
      const Rbyte* row1 = raw_ptr + (size_t)y1_idx * row_stride;

      for (int x = 0; x < new_w; ++x) {
        const auto& w = hw[x];
        float w00 = w.dx0 * dy0;
        float w10 = w.dx1 * dy0;
        float w01 = w.dx0 * dy1;
        float w11 = w.dx1 * dy1;
        size_t off00 = (size_t)w.x0 * 3;
        size_t off10 = (size_t)w.x1_idx * 3;
        size_t dst_idx = dst_base + x;

        for (int c = 0; c < 3; ++c) {
          float p00 = (float)row0[off00 + c];
          float p10 = (float)row0[off10 + c];
          float p01 = (float)row1[off00 + c];
          float p11 = (float)row1[off10 + c];
          out_ptr[(size_t)c * plane_size + dst_idx] = (w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11) * val_scale;
        }
      }
    }
  } else if (is_raw_data && !is_ch_first) {
    size_t plane_src = (size_t)orig_w * orig_h;
    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(orig_h - 1)) src_y = (float)(orig_h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, orig_h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;

      for (int x = 0; x < new_w; ++x) {
        const auto& w = hw[x];
        float w00 = w.dx0 * dy0;
        float w10 = w.dx1 * dy0;
        float w01 = w.dx0 * dy1;
        float w11 = w.dx1 * dy1;
        size_t idx00 = (size_t)w.x0 + (size_t)y0 * orig_w;
        size_t idx10 = (size_t)w.x1_idx + (size_t)y0 * orig_w;
        size_t idx01 = (size_t)w.x0 + (size_t)y1_idx * orig_w;
        size_t idx11 = (size_t)w.x1_idx + (size_t)y1_idx * orig_w;
        size_t dst_idx = dst_base + x;

        for (int c = 0; c < 3; ++c) {
          size_t c_off = (size_t)std::min(c, nch - 1) * plane_src;
          float p00 = (float)raw_ptr[idx00 + c_off];
          float p10 = (float)raw_ptr[idx10 + c_off];
          float p01 = (float)raw_ptr[idx01 + c_off];
          float p11 = (float)raw_ptr[idx11 + c_off];
          out_ptr[(size_t)c * plane_size + dst_idx] = (w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11) * val_scale;
        }
      }
    }
  } else {
    size_t plane_src = (size_t)orig_w * orig_h;
    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(orig_h - 1)) src_y = (float)(orig_h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, orig_h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;

      for (int x = 0; x < new_w; ++x) {
        const auto& w = hw[x];
        float w00 = w.dx0 * dy0;
        float w10 = w.dx1 * dy0;
        float w01 = w.dx0 * dy1;
        float w11 = w.dx1 * dy1;
        size_t idx00 = (size_t)w.x0 + (size_t)y0 * orig_w;
        size_t idx10 = (size_t)w.x1_idx + (size_t)y0 * orig_w;
        size_t idx01 = (size_t)w.x0 + (size_t)y1_idx * orig_w;
        size_t idx11 = (size_t)w.x1_idx + (size_t)y1_idx * orig_w;
        size_t dst_idx = dst_base + x;

        for (int c = 0; c < 3; ++c) {
          size_t c_off = (size_t)std::min(c, nch - 1) * plane_src;
          float p00 = (float)dbl_ptr[idx00 + c_off];
          float p10 = (float)dbl_ptr[idx10 + c_off];
          float p01 = (float)dbl_ptr[idx01 + c_off];
          float p11 = (float)dbl_ptr[idx11 + c_off];
          out_ptr[(size_t)c * plane_size + dst_idx] = (w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11) * val_scale;
        }
      }
    }
  }
}

static uint64_t raw_image_hash(SEXP img, size_t* nbytes, int dims_out[3]) {
  const size_t n = (size_t)Rf_xlength(img);
  if (nbytes) *nbytes = n;
  SEXP d = Rf_getAttrib(img, R_DimSymbol);
  dims_out[0] = dims_out[1] = dims_out[2] = 0;
  if (d != R_NilValue) {
    const int nd = std::min(3, Rf_length(d));
    for (int k = 0; k < nd; ++k) dims_out[k] = INTEGER(d)[k];
  }
  return hash_bytes64(RAW(img), n);
}

// ==============================================================================
// CUDA GRAPH FOR FIXED-SHAPE YOLO INFERENCE (opt-in: PLIMAN_CUDA_GRAPH=1)
//
// Video inference runs the same model on a fixed [1, 3, S, S] input frame after frame.
// With the CUDA execution provider, most of the time of such a small model is spent
// launching kernels one by one from the CPU. ONNX Runtime can record the whole model as
// a CUDA graph and replay it with a single launch (`enable_cuda_graph`), but only when
// every run uses the same device buffers, which requires IOBinding.
//
// yolo_session_run() keeps the callers' contract (CPU input in, CPU outputs out):
//   * the first eligible call runs normally and records the output shapes;
//   * a dedicated session with `enable_cuda_graph=1` is created for the same model, with
//     input/output tensors allocated once on the GPU and bound to it. It is separate from
//     the regular cached session so that images, tiles or other sizes never replay a
//     graph recorded for another shape;
//   * later calls copy the frame into the bound GPU input (cudaMemcpy), replay the graph
//     with RunWithBinding() and copy the outputs back into fresh CPU tensors.
// ONNX Runtime 1.20 has no host<->device copy in its C API, so cudaMemcpy/cudaSetDevice
// are resolved from the CUDA runtime library that the CUDA provider has already loaded.
// Any mismatch (other input shape or type, other model, another provider) or failure
// (graph capture refused because some node runs on the CPU, missing cudart, out of
// memory) falls back to a normal Run; a failed configuration is not retried until the
// sessions are cleared.
// ==============================================================================

typedef int (*CudaMemcpyFn)(void*, const void*, size_t, int);
typedef int (*CudaSetDeviceFn)(int);

struct CudaRuntimeFns {
  bool tried = false;
  CudaMemcpyFn memcpy_fn = NULL;
  CudaSetDeviceFn set_device = NULL;
  std::string lib;
};
static CudaRuntimeFns g_cudart;

static bool load_cudart(std::string* err) {
  if (g_cudart.tried) {
    if (!g_cudart.memcpy_fn && err) *err = "CUDA runtime library (cudart) not found";
    return g_cudart.memcpy_fn != NULL;
  }
  g_cudart.tried = true;
#ifdef _WIN32
  const char* names[] = { "cudart64_12.dll", "cudart64_13.dll", "cudart64_110.dll", "cudart64_11.dll" };
  for (const char* nm : names) {
    HMODULE h = GetModuleHandleA(nm);  // already loaded by the CUDA provider
    if (!h) h = LoadLibraryA(nm);
    if (!h) continue;
    CudaMemcpyFn m = (CudaMemcpyFn)GetProcAddress(h, "cudaMemcpy");
    CudaSetDeviceFn d = (CudaSetDeviceFn)GetProcAddress(h, "cudaSetDevice");
    if (m && d) { g_cudart.memcpy_fn = m; g_cudart.set_device = d; g_cudart.lib = nm; break; }
  }
#else
  const char* names[] = { "libcudart.so.12", "libcudart.so.13", "libcudart.so.11.0", "libcudart.so" };
  for (const char* nm : names) {
    void* h = dlopen(nm, RTLD_NOW | RTLD_NOLOAD);
    if (!h) h = dlopen(nm, RTLD_NOW | RTLD_GLOBAL);
    if (!h) continue;
    CudaMemcpyFn m = (CudaMemcpyFn)dlsym(h, "cudaMemcpy");
    CudaSetDeviceFn d = (CudaSetDeviceFn)dlsym(h, "cudaSetDevice");
    if (m && d) { g_cudart.memcpy_fn = m; g_cudart.set_device = d; g_cudart.lib = nm; break; }
  }
#endif
  if (!g_cudart.memcpy_fn && err) *err = "CUDA runtime library (cudart) not found";
  return g_cudart.memcpy_fn != NULL;
}

static size_t ort_elem_size(ONNXTensorElementDataType t) {
  switch (t) {
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT: return 4;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16: return 2;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_DOUBLE: return 8;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64: return 8;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT32: return 4;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_UINT8: return 1;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_INT8: return 1;
  case ONNX_TENSOR_ELEMENT_DATA_TYPE_BOOL: return 1;
  default: return 0;
  }
}

// Shape, element type and byte size of a tensor; false for non-tensors or unknown types.
static bool ort_tensor_info(const OrtApi* ort, const OrtValue* v, std::vector<int64_t>& dims,
                            ONNXTensorElementDataType& type, size_t& bytes) {
  OrtTensorTypeAndShapeInfo* info = NULL;
  if (!v) return false;
  OrtStatus* st = ort->GetTensorTypeAndShape(v, &info);
  if (st) { ort->ReleaseStatus(st); return false; }
  size_t nd = 0, count = 0;
  bool ok = true;
  ort_ignore_status(ort, ort->GetTensorElementType(info, &type));
  ort_ignore_status(ort, ort->GetDimensionsCount(info, &nd));
  dims.assign(nd, 0);
  if (nd) ort_ignore_status(ort, ort->GetDimensions(info, dims.data(), nd));
  st = ort->GetTensorShapeElementCount(info, &count);
  if (st) { ort->ReleaseStatus(st); ok = false; }
  ort->ReleaseTensorTypeAndShapeInfo(info);
  const size_t es = ort_elem_size(type);
  if (!ok || es == 0) return false;
  for (int64_t d : dims) if (d <= 0) return false;
  bytes = count * es;
  return true;
}

struct YoloGraphState {
  std::string key;
  bool ready = false;
  bool failed = false;
  int device = 0;
  OrtSession* session = NULL;
  OrtSessionOptions* options = NULL;
  OrtMemoryInfo* dev_mem = NULL;
  OrtAllocator* dev_alloc = NULL;
  OrtIoBinding* binding = NULL;
  OrtValue* d_in = NULL;
  size_t in_bytes = 0;
  std::vector<OrtValue*> d_out;
  std::vector<std::vector<int64_t> > out_dims;
  std::vector<ONNXTensorElementDataType> out_types;
  std::vector<size_t> out_bytes;
  std::vector<std::string> out_names;
  // Counters reported by yolo_cuda_graph_status_cpp().
  uint64_t n_graph = 0;
  uint64_t n_fallback = 0;
  int n_builds = 0;
  double build_ms = 0.0;
  std::string last_error;
};
static YoloGraphState g_yolo_graph;
static std::mutex g_yolo_graph_mutex;

// Releases the GPU buffers and the dedicated session; keeps nothing but the counters.
static void yolo_graph_release_locked(const OrtApi* ort, YoloGraphState& g) {
  if (ort) {
    if (g.binding) ort->ReleaseIoBinding(g.binding);
    if (g.d_in) ort->ReleaseValue(g.d_in);
    for (OrtValue* v : g.d_out) if (v) ort->ReleaseValue(v);
    if (g.dev_alloc) ort->ReleaseAllocator(g.dev_alloc);
    if (g.dev_mem) ort->ReleaseMemoryInfo(g.dev_mem);
    if (g.session) ort->ReleaseSession(g.session);
    if (g.options) ort->ReleaseSessionOptions(g.options);
  }
  g.binding = NULL; g.d_in = NULL; g.d_out.clear();
  g.dev_alloc = NULL; g.dev_mem = NULL; g.session = NULL; g.options = NULL;
  g.ready = false;
  g.out_dims.clear(); g.out_types.clear(); g.out_bytes.clear(); g.out_names.clear();
}

static void yolo_graph_clear() {
  std::lock_guard<std::mutex> lk(g_yolo_graph_mutex);
  yolo_graph_release_locked(g_ort_api, g_yolo_graph);
  g_yolo_graph.key.clear();
  g_yolo_graph.failed = false;
  g_yolo_graph.n_builds = 0;
}

static bool yolo_graph_fail(const OrtApi* ort, YoloGraphState& g, OrtStatus* st, const std::string& what) {
  g.last_error = what;
  if (st) { g.last_error += std::string(": ") + ort->GetErrorMessage(st); ort->ReleaseStatus(st); }
  yolo_graph_release_locked(ort, g);
  g.failed = true;
  return false;
}

// Builds the dedicated graph session and its bound GPU buffers from a successful normal
// run (its outputs give the shapes). Called with the mutex held; never throws, since it
// may run on the prefetch worker thread.
static bool yolo_graph_build_locked(const OrtApi* ort, YoloGraphState& g, const std::string& model_path,
                                    int num_threads, int device, const char* in_name,
                                    const std::vector<int64_t>& in_dims, ONNXTensorElementDataType in_type,
                                    size_t in_bytes, const char* const* out_names, size_t n_out,
                                    OrtValue* const* ref_outputs) {
  auto t0 = std::chrono::steady_clock::now();
  std::string err;
  if (g_ort_env == NULL) return yolo_graph_fail(ort, g, NULL, "no ONNX Runtime environment");
  if (!load_cudart(&err)) return yolo_graph_fail(ort, g, NULL, err);
  g.device = device;
  for (size_t i = 0; i < n_out; ++i) {
    std::vector<int64_t> d; ONNXTensorElementDataType t; size_t b = 0;
    if (!ort_tensor_info(ort, ref_outputs[i], d, t, b))
      return yolo_graph_fail(ort, g, NULL, "output with dynamic or unsupported type");
    g.out_dims.push_back(d); g.out_types.push_back(t); g.out_bytes.push_back(b);
    g.out_names.push_back(out_names[i]);
  }

  OrtStatus* st = ort->CreateSessionOptions(&g.options);
  if (st || !g.options) return yolo_graph_fail(ort, g, st, "CreateSessionOptions");
  if (num_threads > 0) ort_ignore_status(ort, ort->SetIntraOpNumThreads(g.options, num_threads));
  ort_ignore_status(ort, ort->SetInterOpNumThreads(g.options, 1));
  ort_ignore_status(ort, ort->SetSessionGraphOptimizationLevel(g.options, ORT_ENABLE_ALL));
  ort_ignore_status(ort, ort->SetSessionLogSeverityLevel(g.options, ORT_LOGGING_LEVEL_ERROR));
  ort_ignore_status(ort, ort->SetSessionExecutionMode(g.options, ORT_SEQUENTIAL));
  ort_ignore_status(ort, ort->DisableMemPattern(g.options));
  if (!append_cuda_provider(ort, g.options, device, &err, true))
    return yolo_graph_fail(ort, g, NULL, "CUDA provider with enable_cuda_graph: " + err);
#ifdef _WIN32
  std::wstring wpath = utf8_to_wide(model_path);
  st = ort->CreateSession(g_ort_env, wpath.c_str(), g.options, &g.session);
#else
  st = ort->CreateSession(g_ort_env, model_path.c_str(), g.options, &g.session);
#endif
  if (st || !g.session) return yolo_graph_fail(ort, g, st, "graph session");

  st = ort->CreateMemoryInfo("Cuda", OrtDeviceAllocator, device, OrtMemTypeDefault, &g.dev_mem);
  if (st || !g.dev_mem) return yolo_graph_fail(ort, g, st, "CUDA memory info");
  st = ort->CreateAllocator(g.session, g.dev_mem, &g.dev_alloc);
  if (st || !g.dev_alloc) return yolo_graph_fail(ort, g, st, "CUDA allocator");
  st = ort->CreateTensorAsOrtValue(g.dev_alloc, in_dims.data(), in_dims.size(), in_type, &g.d_in);
  if (st || !g.d_in) return yolo_graph_fail(ort, g, st, "GPU input buffer");
  g.in_bytes = in_bytes;
  g.d_out.assign(n_out, (OrtValue*)NULL);
  for (size_t i = 0; i < n_out; ++i) {
    st = ort->CreateTensorAsOrtValue(g.dev_alloc, g.out_dims[i].data(), g.out_dims[i].size(),
                                     g.out_types[i], &g.d_out[i]);
    if (st || !g.d_out[i]) return yolo_graph_fail(ort, g, st, "GPU output buffer");
  }
  st = ort->CreateIoBinding(g.session, &g.binding);
  if (st || !g.binding) return yolo_graph_fail(ort, g, st, "IoBinding");
  st = ort->BindInput(g.binding, in_name, g.d_in);
  if (st) return yolo_graph_fail(ort, g, st, "BindInput");
  for (size_t i = 0; i < n_out; ++i) {
    st = ort->BindOutput(g.binding, g.out_names[i].c_str(), g.d_out[i]);
    if (st) return yolo_graph_fail(ort, g, st, "BindOutput");
  }
  g.ready = true;
  g.build_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  return true;
}

// One replay: frame to GPU, graph launch, outputs back to new CPU tensors.
static OrtStatus* yolo_graph_run_locked(const OrtApi* ort, YoloGraphState& g, const OrtRunOptions* ro,
                                        const void* host_in, OrtValue** outputs, std::string& err) {
  if (g_cudart.set_device(g.device) != 0) { err = "cudaSetDevice failed"; return NULL; }
  void* d_in_ptr = NULL;
  OrtStatus* st = ort->GetTensorMutableData(g.d_in, &d_in_ptr);
  if (st) return st;
  int ce = g_cudart.memcpy_fn(d_in_ptr, host_in, g.in_bytes, 1 /* cudaMemcpyHostToDevice */);
  if (ce != 0) { err = "cudaMemcpy to GPU failed (" + std::to_string(ce) + ")"; return NULL; }
  st = ort->RunWithBinding(g.session, ro, g.binding);
  if (st) return st;
  if (g_ort_api_version >= 11) {
    st = ort->SynchronizeBoundOutputs(g.binding);
    if (st) return st;
  }
  OrtAllocator* cpu_alloc = NULL;
  st = ort->GetAllocatorWithDefaultOptions(&cpu_alloc);
  if (st) return st;
  const size_t n_out = g.d_out.size();
  for (size_t i = 0; i < n_out; ++i) {
    OrtValue* h = NULL;
    st = ort->CreateTensorAsOrtValue(cpu_alloc, g.out_dims[i].data(), g.out_dims[i].size(), g.out_types[i], &h);
    if (st || !h) {
      for (size_t k = 0; k < i; ++k) { ort->ReleaseValue(outputs[k]); outputs[k] = NULL; }
      if (!st) err = "CPU output tensor";
      return st;
    }
    void* hp = NULL; void* dp = NULL;
    ort_ignore_status(ort, ort->GetTensorMutableData(h, &hp));
    ort_ignore_status(ort, ort->GetTensorMutableData(g.d_out[i], &dp));
    ce = g_cudart.memcpy_fn(hp, dp, g.out_bytes[i], 2 /* cudaMemcpyDeviceToHost */);
    outputs[i] = h;
    if (ce != 0) {
      for (size_t k = 0; k <= i; ++k) { ort->ReleaseValue(outputs[k]); outputs[k] = NULL; }
      err = "cudaMemcpy from GPU failed (" + std::to_string(ce) + ")";
      return NULL;
    }
  }
  return NULL;
}

struct YoloRunCtx {
  const std::string* model_path = NULL;
  int num_threads = 0;
  int device_id = -1;
  bool use_gpu = false;
  const SessionMeta* meta = NULL;
};

// Drop-in replacement for ort->Run() on single-input YOLO models (see the notes above).
static OrtStatus* yolo_session_run(const OrtApi* ort, OrtSession* session, const OrtRunOptions* ro,
                                   const char* const* in_names, const OrtValue* const* inputs, size_t n_in,
                                   const char* const* out_names, size_t n_out, OrtValue** outputs,
                                   const YoloRunCtx& ctx) {
  const bool eligible = env_flag_on("PLIMAN_CUDA_GRAPH") && ctx.use_gpu && ctx.model_path &&
    ctx.meta && ctx.meta->provider == "cuda" && n_in == 1 && n_out > 0 && g_ort_api_version >= 13;
  if (!eligible) return ort->Run(session, ro, in_names, inputs, n_in, out_names, n_out, outputs);

  std::vector<int64_t> in_dims; ONNXTensorElementDataType in_type; size_t in_bytes = 0;
  if (!ort_tensor_info(ort, inputs[0], in_dims, in_type, in_bytes))
    return ort->Run(session, ro, in_names, inputs, n_in, out_names, n_out, outputs);
  const int device = ctx.device_id >= 0 ? ctx.device_id : 0;
  std::string key = *ctx.model_path + "|" + std::to_string(device) + "|" + std::to_string((int)in_type) +
    "|" + std::to_string(env_flag_on("PLIMAN_CUDA_NHWC") ? 1 : 0);
  for (int64_t d : in_dims) key += "x" + std::to_string(d);

  std::lock_guard<std::mutex> lk(g_yolo_graph_mutex);
  YoloGraphState& g = g_yolo_graph;
  if (g.key == key && g.ready) {
    void* host_in = NULL;
    OrtStatus* st = ort->GetTensorMutableData(const_cast<OrtValue*>(inputs[0]), &host_in);
    std::string err;
    if (!st) st = yolo_graph_run_locked(ort, g, ro, host_in, outputs, err);
    if (!st && err.empty()) { g.n_graph++; return NULL; }
    yolo_graph_fail(ort, g, st, err.empty() ? std::string("graph run") : err);
    for (size_t i = 0; i < n_out; ++i) outputs[i] = NULL;
  }
  g.n_fallback++;
  OrtStatus* st = ort->Run(session, ro, in_names, inputs, n_in, out_names, n_out, outputs);
  if (st != NULL || (g.key == key && g.failed)) return st;
  if (g.key != key) {
    // New model, size or device: forget the previous graph and build one for this shape.
    // A caller alternating between sizes would rebuild the session at every switch, so
    // building stops after a few attempts (until pliman_cuda_graph() resets it).
    if (g.n_builds >= 4) {
      g.last_error = "input shape keeps changing; CUDA graph disabled until reset";
      return NULL;
    }
    g.n_builds++;
    yolo_graph_release_locked(ort, g);
    g.key = key;
    g.failed = false;
    yolo_graph_build_locked(ort, g, *ctx.model_path, ctx.num_threads, device, in_names[0],
                            in_dims, in_type, in_bytes, out_names, n_out, outputs);
  }
  return NULL;
}

// [[Rcpp::export]]
Rcpp::List yolo_cuda_graph_status_cpp() {
  std::lock_guard<std::mutex> lk(g_yolo_graph_mutex);
  const YoloGraphState& g = g_yolo_graph;
  std::string state = g.ready ? "active" : (g.failed ? "failed" : (g.key.empty() ? "idle" : "pending"));
  return Rcpp::List::create(
    Rcpp::Named("enabled") = env_flag_on("PLIMAN_CUDA_GRAPH"),
    Rcpp::Named("nhwc") = env_flag_on("PLIMAN_CUDA_NHWC"),
    Rcpp::Named("state") = state,
    Rcpp::Named("graph_runs") = (double)g.n_graph,
    Rcpp::Named("normal_runs") = (double)g.n_fallback,
    Rcpp::Named("build_ms") = g.build_ms,
    Rcpp::Named("cudart") = g_cudart.lib,
    Rcpp::Named("last_error") = g.last_error);
}

// [[Rcpp::export]]
void yolo_cuda_graph_reset_cpp() {
  yolo_graph_clear();
  std::lock_guard<std::mutex> lk(g_yolo_graph_mutex);
  g_yolo_graph.n_graph = 0;
  g_yolo_graph.n_fallback = 0;
  g_yolo_graph.n_builds = 0;
  g_yolo_graph.build_ms = 0.0;
  g_yolo_graph.last_error.clear();
}

// Starts inference of `img` (an interleaved [3, W, H] raw frame) in the background; see
// the YoloPrefetch notes above. Returns FALSE, without starting anything, for inputs the
// prefetch path does not cover (non-raw frames, models with extra inputs such as
// YOLO-World text features); the caller then simply runs run_yolo_cpp() as usual.
// [[Rcpp::export]]
bool yolo_prefetch_cpp(SEXP img,
                       std::string model_path,
                       std::string lib_path,
                       int num_threads = 0,
                       bool use_gpu = false,
                       int device_id = -1,
                       int target_size = 640) {
  yolo_prefetch_discard();
  if (TYPEOF(img) != RAWSXP) return false;
  SEXP dim_attr = Rf_getAttrib(img, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) != 3 || INTEGER(dim_attr)[0] != 3) return false;

  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  if (cs.meta == NULL || cs.meta->in_names.size() != 1) return false;
  SessionMeta* meta = cs.meta;

  YoloPrefetch& pf = g_yolo_prefetch;
  const int eff_ts = (target_size > 0) ? target_size : 640;
  // Fresh buffer and preprocessing cache: the letterbox fast path in
  // preprocess_yolo_to_float_vec() reuses padding already present in its output buffer,
  // which is only valid for the buffer that cache was built with.
  pf.input.clear();
  invalidate_yolo_preproc_cache();
  int ow = 0, oh = 0;
  preprocess_yolo_to_float_vec(img, eff_ts, pf.input, ow, oh, pf.gain, pf.pad_x, pf.pad_y);
  invalidate_yolo_preproc_cache();
  pf.orig_w = ow;
  pf.orig_h = oh;
  pf.in_w = eff_ts;
  pf.in_h = eff_ts;

  const int64_t in_shape[4] = { 1, 3, pf.in_h, pf.in_w };
  const size_t total = pf.input.size();
  OrtStatus* st = NULL;
  if (meta->in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    float_vec_to_half(pf.input, pf.input_fp16);
    st = ort->CreateTensorWithDataAsOrtValue(cs.mem_info, pf.input_fp16.data(), total * sizeof(uint16_t),
                                             in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &pf.in_tensor);
  } else if (meta->in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT) {
    st = ort->CreateTensorWithDataAsOrtValue(cs.mem_info, pf.input.data(), total * sizeof(float),
                                             in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &pf.in_tensor);
  } else {
    return false;
  }
  if (st != NULL || pf.in_tensor == NULL) {
    if (st) ort->ReleaseStatus(st);
    pf.in_tensor = NULL;
    return false;
  }
  (void)ort->CreateRunOptions(&pf.run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(pf.run_options, ORT_LOGGING_LEVEL_ERROR);

  pf.src_hash = raw_image_hash(img, &pf.src_bytes, pf.src_dims);
  pf.model_path = model_path;
  pf.num_threads = num_threads;
  pf.use_gpu = use_gpu;
  pf.device_id = device_id;
  pf.target_size = eff_ts;
  pf.session = cs.session;
  pf.outputs.assign(meta->out_names.size(), (OrtValue*)NULL);
  pf.status = NULL;
  pf.active = true;
  pf.n_submitted++;

  // Everything the worker reads is owned by the slot or by the cached session metadata.
  const char* const* in_names = meta->in_names.data();
  const char* const* out_names = meta->out_names.data();
  const size_t n_out = meta->out_names.size();
  OrtSession* session = cs.session;
  YoloRunCtx rctx;
  rctx.model_path = &pf.model_path;  // owned by the slot, alive until the worker is joined
  rctx.num_threads = num_threads;
  rctx.device_id = device_id;
  rctx.use_gpu = use_gpu;
  rctx.meta = meta;
  pf.worker = std::thread([ort, session, in_names, out_names, n_out, rctx]() {
    YoloPrefetch& p = g_yolo_prefetch;
    p.status = yolo_session_run(ort, session, p.run_options, in_names, (const OrtValue* const*)&p.in_tensor, 1,
                                out_names, n_out, p.outputs.data(), rctx);
  });
  return true;
}

// Prefetch counters: submitted, used by run_yolo_cpp(), discarded (mismatch/flush).
// [[Rcpp::export]]
Rcpp::IntegerVector yolo_prefetch_stats_cpp() {
  return Rcpp::IntegerVector::create(
    Rcpp::Named("submitted") = (int)g_yolo_prefetch.n_submitted,
    Rcpp::Named("used") = (int)g_yolo_prefetch.n_used,
    Rcpp::Named("discarded") = (int)g_yolo_prefetch.n_discarded
  );
}

// Waits for and drops any pending prefetch (end of a video loop, interrupts).
// [[Rcpp::export]]
void yolo_prefetch_cancel_cpp() {
  yolo_prefetch_discard();
}

// Outputs computed by a caller for the next run_yolo_cpp() call: one slice of a batched
// Run (run_yolo_tiles_cpp() tile batching). Set immediately before the call and consumed
// by it, on the R thread, so there is no ambiguity about which call it belongs to.
struct YoloInjected {
  bool active = false;
  std::vector<OrtValue*> outputs;   // views onto the batch outputs; released by the consumer
  int64_t in_w = 0, in_h = 0;
  int orig_w = 0, orig_h = 0;
  double gain = 1.0, pad_x = 0.0, pad_y = 0.0;
  size_t total_floats = 0;
};
static YoloInjected g_yolo_inject;

// If the pending prefetch was made for exactly this request, waits for it and hands its
// outputs, input tensor, run options and status over to the caller (who releases them).
static bool yolo_prefetch_take(SEXP tensor_vec, const std::string& model_path, int num_threads,
                               bool use_gpu, int device_id, int target_size, bool has_extra_inputs,
                               YoloPrefetch** out) {
  YoloPrefetch& pf = g_yolo_prefetch;
  if (!pf.active) return false;
  bool match = !has_extra_inputs && TYPEOF(tensor_vec) == RAWSXP &&
               pf.model_path == model_path && pf.num_threads == num_threads &&
               pf.use_gpu == use_gpu && pf.device_id == device_id &&
               pf.target_size == ((target_size > 0) ? target_size : 640);
  if (match) {
    size_t nb = 0;
    int dims[3];
    const uint64_t h = raw_image_hash(tensor_vec, &nb, dims);
    match = (h == pf.src_hash && nb == pf.src_bytes && dims[0] == pf.src_dims[0] &&
             dims[1] == pf.src_dims[1] && dims[2] == pf.src_dims[2]);
  }
  if (!match) {
    yolo_prefetch_discard();
    return false;
  }
  yolo_prefetch_join();
  pf.active = false;
  pf.n_used++;
  *out = &pf;
  return true;
}

// [[Rcpp::export]]
Rcpp::List run_yolo_cpp(
    SEXP tensor_vec,
    double orig_w,
    double orig_h,
    double conf_threshold = 0.25,
    double iou_threshold = 0.45,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1,
    bool need_masks = true,
    bool return_features = false,
    Rcpp::Nullable<Rcpp::NumericVector> txt_feats = R_NilValue,
    int target_size = 640,
    int max_nms = 30000,
    int max_det = 0,
    bool filter_nested = false,
    Rcpp::Nullable<Rcpp::IntegerMatrix> labels_buffer = R_NilValue
) {
  auto t_start_all = std::chrono::high_resolution_clock::now();
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  const std::vector<const char*>* in_names_ptr = NULL;
  const std::vector<const char*>* out_names_ptr = NULL;
  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names_v, out_names_v;
  if (cs.meta != NULL && !cs.meta->in_names.empty()) {
    in_names_ptr = &cs.meta->in_names;
    out_names_ptr = &cs.meta->out_names;
  } else {
    get_session_io_names(ort, session, in_names_str, in_names_v, out_names_str, out_names_v);
    in_names_ptr = &in_names_v;
    out_names_ptr = &out_names_v;
  }
  const std::vector<const char*>& in_names = *in_names_ptr;
  const std::vector<const char*>& out_names = *out_names_ptr;

  auto t_after_session = std::chrono::high_resolution_clock::now();

  // Outputs already computed elsewhere for this exact input: a slice of a batched tile
  // Run (injected by run_yolo_tiles_cpp) or a background Run started by
  // yolo_prefetch_cpp(). Either way only post-processing remains.
  YoloPrefetch* pf_take = NULL;
  YoloInjected inj;
  const bool used_inject = g_yolo_inject.active;
  if (used_inject) {
    inj = g_yolo_inject;
    g_yolo_inject.active = false;
    g_yolo_inject.outputs.clear();
  }
  const bool used_prefetch = used_inject ||
    yolo_prefetch_take(tensor_vec, model_path, num_threads, use_gpu, device_id,
                       target_size, in_names.size() != 1, &pf_take);

  static std::vector<float> input_vals;
  int64_t in_w = 640;
  int64_t in_h = 640;
  size_t total_floats = 0;
  bool has_pre_gain = false;
  double pre_gain = 1.0, pre_pad_x = 0.0, pre_pad_y = 0.0;

  SEXP dim_attr = Rf_getAttrib(tensor_vec, R_DimSymbol);
  SEXP ts_attr = Rf_getAttrib(tensor_vec, Rf_install("target_size"));
  bool is_raw_image = (TYPEOF(tensor_vec) == RAWSXP) ||
                      (dim_attr != R_NilValue && Rf_length(dim_attr) >= 2 && Rf_length(dim_attr) <= 3 && ts_attr == R_NilValue);

  if (used_inject) {
    if (orig_w <= 0) orig_w = (double)inj.orig_w;
    if (orig_h <= 0) orig_h = (double)inj.orig_h;
    in_w = inj.in_w;
    in_h = inj.in_h;
    total_floats = inj.total_floats;
    has_pre_gain = true;
    pre_gain = inj.gain;
    pre_pad_x = inj.pad_x;
    pre_pad_y = inj.pad_y;
  } else if (used_prefetch) {
    // same values preprocess_yolo_to_float_vec() produced for this frame at submit time
    if (orig_w <= 0) orig_w = (double)pf_take->orig_w;
    if (orig_h <= 0) orig_h = (double)pf_take->orig_h;
    in_w = pf_take->in_w;
    in_h = pf_take->in_h;
    total_floats = pf_take->input.size();
    has_pre_gain = true;
    pre_gain = pf_take->gain;
    pre_pad_x = pf_take->pad_x;
    pre_pad_y = pf_take->pad_y;
  } else if (is_raw_image) {
    int ow_img = 0, oh_img = 0;
    int eff_ts = (target_size > 0) ? target_size : 640;
    preprocess_yolo_to_float_vec(tensor_vec, eff_ts, input_vals, ow_img, oh_img, pre_gain, pre_pad_x, pre_pad_y);
    if (orig_w <= 0) orig_w = (double)ow_img;
    if (orig_h <= 0) orig_h = (double)oh_img;
    in_w = eff_ts;
    in_h = eff_ts;
    total_floats = input_vals.size();
    has_pre_gain = true;
  } else {
    Rcpp::NumericVector tv(tensor_vec);
    total_floats = tv.size();
    if (tv.hasAttribute("target_size")) {
      int ts = Rcpp::as<int>(tv.attr("target_size"));
      in_w = ts;
      in_h = ts;
    } else if (tv.hasAttribute("dims")) {
      Rcpp::IntegerVector d = tv.attr("dims");
      if (d.size() >= 4) {
        in_h = d[2];
        in_w = d[3];
      }
    } else if (total_floats > 0) {
      int64_t plane = (int64_t)(total_floats / 3);
      int64_t side = (int64_t)std::round(std::sqrt((double)plane));
      if (side * side == plane) {
        in_w = side;
        in_h = side;
      }
    }
    if (tv.hasAttribute("gain") && tv.hasAttribute("pad_x") && tv.hasAttribute("pad_y")) {
      pre_gain = Rcpp::as<double>(tv.attr("gain"));
      pre_pad_x = Rcpp::as<double>(tv.attr("pad_x"));
      pre_pad_y = Rcpp::as<double>(tv.attr("pad_y"));
      has_pre_gain = true;
    }
    input_vals.resize(total_floats);
    invalidate_yolo_preproc_cache();
    const double* t_ptr = REAL(tv);
    #pragma omp parallel for schedule(static) if(total_floats > 10000)
    for (int i = 0; i < (int)total_floats; ++i) input_vals[i] = (float)t_ptr[i];
  }
  auto t_after_preproc = std::chrono::high_resolution_clock::now();
  int64_t in_shape[4] = {1, 3, in_h, in_w};

  ONNXTensorElementDataType in_elem_type = (cs.meta != NULL) ? cs.meta->in_elem_type : session_input_type(ort, session, 0);

  OrtValue* in_tensor = NULL;
  std::vector<uint16_t> in_fp16;
  if (used_inject) {
    in_tensor = NULL;  // the batch input belongs to run_yolo_tiles_cpp()
  } else if (used_prefetch) {
    // ownership moves to this call (released at the end, as for a local tensor)
    in_tensor = pf_take->in_tensor;
    pf_take->in_tensor = NULL;
  } else if (in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    in_fp16.resize(total_floats);
    #pragma omp parallel for schedule(static) if(total_floats > 10000)
    for (int i = 0; i < (int)total_floats; ++i) {
      in_fp16[i] = float_to_half(input_vals[i]);
    }
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, in_fp16.data(), total_floats * sizeof(uint16_t),
      in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &in_tensor
    );
  } else {
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, input_vals.data(), total_floats * sizeof(float),
      in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
    );
  }

  std::vector<const char*> run_in_names;
  std::vector<OrtValue*> run_in_tensors;
  run_in_names.push_back(in_names[0]);
  run_in_tensors.push_back(in_tensor);

  OrtValue* txt_tensor = NULL;
  std::vector<float> txt_vals;
  if (in_names.size() >= 2 && txt_feats.isNotNull()) {
    Rcpp::NumericVector tf(txt_feats.get());
    int num_txt_floats = tf.size();
    int num_classes_txt = num_txt_floats / 512;
    if (num_classes_txt < 1) num_classes_txt = 1;
    int64_t txt_shape[3] = {1, (int64_t)num_classes_txt, 512};
    txt_vals.resize(num_txt_floats);
    for (int i = 0; i < num_txt_floats; ++i) txt_vals[i] = (float)tf[i];
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, txt_vals.data(), num_txt_floats * sizeof(float),
      txt_shape, 3, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &txt_tensor
    );
    run_in_names.push_back(in_names[1]);
    run_in_tensors.push_back(txt_tensor);
  }

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t num_outputs = out_names.size();
  std::vector<OrtValue*> out_tensors(num_outputs, NULL);
  OrtStatus* status = NULL;
  if (used_inject) {
    for (size_t k = 0; k < num_outputs && k < inj.outputs.size(); ++k) out_tensors[k] = inj.outputs[k];
    for (size_t k = num_outputs; k < inj.outputs.size(); ++k) if (inj.outputs[k]) ort->ReleaseValue(inj.outputs[k]);
  } else if (used_prefetch) {
    for (size_t k = 0; k < num_outputs && k < pf_take->outputs.size(); ++k) {
      out_tensors[k] = pf_take->outputs[k];
      pf_take->outputs[k] = NULL;
    }
    status = pf_take->status;
    pf_take->status = NULL;
    if (pf_take->run_options) ort->ReleaseRunOptions(pf_take->run_options);
    pf_take->run_options = NULL;
    pf_take->session = NULL;
  } else {
    YoloRunCtx rctx;
    rctx.model_path = &model_path;
    rctx.num_threads = num_threads;
    rctx.device_id = device_id;
    rctx.use_gpu = use_gpu;
    rctx.meta = cs.meta;
    status = yolo_session_run(
      ort, session, run_options, run_in_names.data(), (const OrtValue* const*)run_in_tensors.data(),
      run_in_tensors.size(), out_names.data(), num_outputs, out_tensors.data(), rctx
    );
  }
  auto t_after_run = std::chrono::high_resolution_clock::now();

  if (txt_tensor) ort->ReleaseValue(txt_tensor);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    if (msg.find("invalid dimensions for input") != std::string::npos) {
      Rcpp::stop("YOLO run failed: The model has fixed static input dimensions.\n" + msg +
                 "\nTo run at different resolutions (e.g. imgsz = " + std::to_string(in_w) +
                 "), re-export the model with dynamic axes: yolo_export(model, dynamic = TRUE)");
    }
    Rcpp::stop("YOLO run failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info0 = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensors[0], &shape_info0);
  size_t dims0_cnt = 0;
  (void)ort->GetDimensionsCount(shape_info0, &dims0_cnt);
  std::vector<int64_t> dims0(dims0_cnt);
  (void)ort->GetDimensions(shape_info0, dims0.data(), dims0_cnt);
  ONNXTensorElementDataType out_elem_type0 = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  (void)ort->GetTensorElementType(shape_info0, &out_elem_type0);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info0);

  size_t total_out0 = 1;
  for (size_t d = 0; d < dims0_cnt; ++d) {
    if (dims0[d] > 0) total_out0 *= (size_t)dims0[d];
  }

  bool is_end2end = false;
  int e2e_num_dets = 0;
  int e2e_num_cols = 0;
  if (dims0_cnt == 3 && (dims0[2] == 6 || dims0[2] == 38 || dims0[2] == 57)) {
    is_end2end = true;
    e2e_num_dets = (int)dims0[1];
    e2e_num_cols = (int)dims0[2];
  }

  bool is_transposed = false;
  int num_features = 0;
  int num_anchors = 0;
  if (!is_end2end && dims0_cnt == 3) {
    if (dims0[1] < dims0[2]) {
      num_features = (int)dims0[1];
      num_anchors  = (int)dims0[2];
      is_transposed = false;
    } else {
      num_anchors  = (int)dims0[1];
      num_features = (int)dims0[2];
      is_transposed = true;
    }
  }

  std::string lower_model = model_path;
  std::transform(lower_model.begin(), lower_model.end(), lower_model.begin(), ::tolower);

  bool is_nas = (lower_model.find("nas") != std::string::npos) ||
                (num_outputs >= 2 && dims0_cnt == 3 && dims0[2] == 4);
  bool is_obb = (lower_model.find("obb") != std::string::npos) ||
                (!is_end2end && !is_nas && num_features == 20);
  bool is_seg = (num_outputs >= 2) && !is_nas;
  int num_mask_coeffs = is_seg ? 32 : 0;
  bool is_pose = !is_seg && !is_obb && !is_nas && ((lower_model.find("pose") != std::string::npos) || (num_features == 56));

  int num_classes = 80;
  if (is_end2end) {
    num_classes = 80;
  } else if (is_nas) {
    num_classes = 80;
  } else if (is_obb) {
    num_classes = (num_features >= 5) ? (num_features - 5) : 15;
  } else if (is_pose) {
    num_classes = 1;
  } else {
    num_classes = num_features - 4 - num_mask_coeffs;
  }
  if (num_classes < 1) num_classes = 1;

  float* data0 = NULL;
  std::vector<float> data0_conv;
  if (out_elem_type0 == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    const uint16_t* raw_fp16 = NULL;
    (void)ort->GetTensorMutableData(out_tensors[0], (void**)&raw_fp16);
    data0_conv.resize(total_out0);
    #pragma omp parallel for schedule(static) if(total_out0 > 10000)
    for (int i = 0; i < (int)total_out0; ++i) {
      data0_conv[i] = half_to_float(raw_fp16[i]);
    }
    data0 = data0_conv.data();
  } else {
    (void)ort->GetTensorMutableData(out_tensors[0], (void**)&data0);
  }

  struct YoloCand {
    float x1, y1, x2, y2;
    float score;
    int class_id;
    std::vector<float> mask_coeffs;
    std::vector<float> keypoints;
    float angle = 0.0f;
    float x_corners[4] = {0};
    float y_corners[4] = {0};
    int anchor = -1;
  };
  std::vector<YoloCand> candidates;

  std::vector<float> data1_conv;
  if (is_nas) {
    int nas_anchors = (int)dims0[1];
    float* data1 = NULL;
    OrtTensorTypeAndShapeInfo* shape_info_nas = NULL;
    (void)ort->GetTensorTypeAndShape(out_tensors[1], &shape_info_nas);
    ONNXTensorElementDataType out_elem_type_nas = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
    if (shape_info_nas) {
      (void)ort->GetTensorElementType(shape_info_nas, &out_elem_type_nas);
      ort->ReleaseTensorTypeAndShapeInfo(shape_info_nas);
    }
    if (out_elem_type_nas == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
      const uint16_t* raw_p16 = NULL;
      (void)ort->GetTensorMutableData(out_tensors[1], (void**)&raw_p16);
      size_t total_out1 = (size_t)nas_anchors * (size_t)num_classes;
      data1_conv.resize(total_out1);
      for (size_t i = 0; i < total_out1; ++i) data1_conv[i] = half_to_float(raw_p16[i]);
      data1 = data1_conv.data();
    } else {
      (void)ort->GetTensorMutableData(out_tensors[1], (void**)&data1);
    }

    for (int a = 0; a < nas_anchors; ++a) {
      float x1 = data0[(size_t)a * 4 + 0];
      float y1 = data0[(size_t)a * 4 + 1];
      float x2 = data0[(size_t)a * 4 + 2];
      float y2 = data0[(size_t)a * 4 + 3];

      float max_s = 0.0f;
      int best_cls = 0;
      for (int c = 0; c < num_classes; ++c) {
        float s = data1[(size_t)a * num_classes + c];
        if (s > max_s) {
          max_s = s;
          best_cls = c;
        }
      }

      if (max_s >= (float)conf_threshold) {
        YoloCand cand;
        cand.x1 = x1; cand.y1 = y1; cand.x2 = x2; cand.y2 = y2;
        cand.score = max_s;
        cand.class_id = best_cls;
        candidates.push_back(cand);
      }
    }
  } else if (is_end2end) {
    for (int i = 0; i < e2e_num_dets; ++i) {
      size_t offset = (size_t)i * e2e_num_cols;
      float x1 = data0[offset + 0];
      float y1 = data0[offset + 1];
      float x2 = data0[offset + 2];
      float y2 = data0[offset + 3];
      float s = data0[offset + 4];
      int cls = (int)std::round(data0[offset + 5]);

      if (s >= (float)conf_threshold) {
        YoloCand cand;
        cand.x1 = x1;
        cand.y1 = y1;
        cand.x2 = x2;
        cand.y2 = y2;
        cand.score = s;
        cand.class_id = cls;

        if (e2e_num_cols >= 38 && is_seg) {
          cand.mask_coeffs.resize(32);
          for (int m = 0; m < 32; ++m) {
            cand.mask_coeffs[m] = data0[offset + 6 + m];
          }
        }
        if (e2e_num_cols >= 57) {
          cand.keypoints.resize(51);
          for (int k = 0; k < 51; ++k) {
            cand.keypoints[k] = data0[offset + 6 + k];
          }
        }
        candidates.push_back(cand);
      }
    }
  } else {
    // Pass 1: best class score per anchor.
    // For the standard [1, nf, na] layout the class scores of one anchor are na floats
    // apart, so a per-anchor inner loop over classes is cache-hostile. Instead walk each
    // class row contiguously over blocks of anchors (class-major), keeping running
    // maxima in two small per-anchor arrays. Ties resolve to the lowest class index,
    // exactly like the original `s > max_s` scan with ascending c.
    static std::vector<float> best_s_buf;
    static std::vector<int> best_c_buf;
    if ((int)best_s_buf.size() < num_anchors) {
      best_s_buf.resize(num_anchors);
      best_c_buf.resize(num_anchors);
    }
    std::fill(best_s_buf.begin(), best_s_buf.begin() + num_anchors, 0.0f);
    std::fill(best_c_buf.begin(), best_c_buf.begin() + num_anchors, 0);
    float* bs_ptr = best_s_buf.data();
    int* bc_ptr = best_c_buf.data();
    const int na = num_anchors;
    const int nf = num_features;
    if (is_pose) {
      #pragma omp parallel for schedule(static) if(na > 4096)
      for (int a = 0; a < na; ++a) {
        bs_ptr[a] = !is_transposed ? data0[(size_t)4 * na + a] : data0[(size_t)a * nf + 4];
      }
    } else if (!is_transposed) {
      const int block = 2048;
      const int n_blocks = (na + block - 1) / block;
      #pragma omp parallel for schedule(static) if((size_t)na * (size_t)num_classes > 200000)
      for (int b = 0; b < n_blocks; ++b) {
        int a0 = b * block;
        int a1 = std::min(na, a0 + block);
        for (int c = 0; c < num_classes; ++c) {
          const float* row = data0 + (size_t)(4 + c) * na;
          for (int a = a0; a < a1; ++a) {
            float s = row[a];
            if (s > bs_ptr[a]) {
              bs_ptr[a] = s;
              bc_ptr[a] = c;
            }
          }
        }
      }
    } else {
      #pragma omp parallel for schedule(static) if((size_t)na * (size_t)num_classes > 200000)
      for (int a = 0; a < na; ++a) {
        const float* row = data0 + (size_t)a * nf + 4;
        float m = 0.0f;
        int mc = 0;
        for (int c = 0; c < num_classes; ++c) {
          if (row[c] > m) {
            m = row[c];
            mc = c;
          }
        }
        bs_ptr[a] = m;
        bc_ptr[a] = mc;
      }
    }

    // Pass 2: build candidates (boxes only) in anchor order; mask coefficients and
    // keypoints are gathered after NMS for the kept detections only.
    const float conf_f = (float)conf_threshold;
    for (int a = 0; a < na; ++a) {
      float max_s = bs_ptr[a];
      if (!(max_s >= conf_f)) continue;
      float cx, cy, w, h;
      if (!is_transposed) {
        cx = data0[(size_t)0 * na + a];
        cy = data0[(size_t)1 * na + a];
        w  = data0[(size_t)2 * na + a];
        h  = data0[(size_t)3 * na + a];
      } else {
        size_t anchor_offset = (size_t)a * nf;
        cx = data0[anchor_offset + 0];
        cy = data0[anchor_offset + 1];
        w  = data0[anchor_offset + 2];
        h  = data0[anchor_offset + 3];
      }

      YoloCand cand;
      cand.score = max_s;
      cand.class_id = is_pose ? 0 : bc_ptr[a];
      cand.anchor = a;

      if (is_obb) {
        float angle = !is_transposed ? data0[(size_t)(4 + num_classes) * na + a] :
                                       data0[(size_t)a * nf + 4 + num_classes];
        cand.angle = angle;
        float cos_val = std::cos(angle);
        float sin_val = std::sin(angle);
        float vec1_x = (w / 2.0f) * cos_val;
        float vec1_y = (w / 2.0f) * sin_val;
        float vec2_x = -(h / 2.0f) * sin_val;
        float vec2_y = (h / 2.0f) * cos_val;

        float pt1_x = cx + vec1_x + vec2_x; float pt1_y = cy + vec1_y + vec2_y;
        float pt2_x = cx + vec1_x - vec2_x; float pt2_y = cy + vec1_y - vec2_y;
        float pt3_x = cx - vec1_x - vec2_x; float pt3_y = cy - vec1_y - vec2_y;
        float pt4_x = cx - vec1_x + vec2_x; float pt4_y = cy - vec1_y + vec2_y;

        cand.x1 = std::min({pt1_x, pt2_x, pt3_x, pt4_x});
        cand.y1 = std::min({pt1_y, pt2_y, pt3_y, pt4_y});
        cand.x2 = std::max({pt1_x, pt2_x, pt3_x, pt4_x});
        cand.y2 = std::max({pt1_y, pt2_y, pt3_y, pt4_y});
        cand.x_corners[0] = pt1_x; cand.y_corners[0] = pt1_y;
        cand.x_corners[1] = pt2_x; cand.y_corners[1] = pt2_y;
        cand.x_corners[2] = pt3_x; cand.y_corners[2] = pt3_y;
        cand.x_corners[3] = pt4_x; cand.y_corners[3] = pt4_y;
      } else {
        cand.x1 = cx - w / 2.0f;
        cand.y1 = cy - h / 2.0f;
        cand.x2 = cx + w / 2.0f;
        cand.y2 = cy + h / 2.0f;
      }
      candidates.push_back(cand);
    }
  }

  // Score-descending order (stable, so ties keep anchor order and results are deterministic).
  std::stable_sort(candidates.begin(), candidates.end(), [](const YoloCand& a, const YoloCand& b) {
    return a.score > b.score;
  });
  if (max_nms > 0 && candidates.size() > (size_t)max_nms) {
    candidates.resize((size_t)max_nms);
  }

  // Class-bucketed greedy NMS. Suppression only happens within a class, so running the
  // greedy pass per class (in global score order) is equivalent to the former global
  // O(n^2) loop that skipped other classes, but compares far fewer pairs and can run
  // classes in parallel.
  std::vector<YoloCand> kept;
  {
    const size_t nc_total = candidates.size();
    std::vector<char> keep_flag(nc_total, 0);
    static std::vector<std::vector<int> > by_class_vec;
    if ((int)by_class_vec.size() < num_classes + 1) {
      by_class_vec.resize(num_classes + 1);
    }
    for (size_t c = 0; c < by_class_vec.size(); ++c) by_class_vec[c].clear();
    for (size_t i = 0; i < nc_total; ++i) {
      int cid = candidates[i].class_id;
      if (cid >= 0 && cid <= num_classes) by_class_vec[cid].push_back((int)i);
    }
    std::vector<std::vector<int>*> buckets;
    buckets.reserve(num_classes);
    for (int c = 0; c <= num_classes; ++c) {
      if (!by_class_vec[c].empty()) buckets.push_back(&by_class_vec[c]);
    }
    const float iou_thr = (float)iou_threshold;
    const int n_buckets = (int)buckets.size();
    #pragma omp parallel for schedule(dynamic, 1) if(n_buckets > 1 && nc_total > 512)
    for (int bi = 0; bi < n_buckets; ++bi) {
      const std::vector<int>& idx = *buckets[bi];
      const size_t m = idx.size();
      std::vector<char> sup(m, 0);
      std::vector<float> areas(m);
      for (size_t q = 0; q < m; ++q) {
        const YoloCand& c = candidates[idx[q]];
        areas[q] = std::max(0.0f, c.x2 - c.x1) * std::max(0.0f, c.y2 - c.y1);
      }
      for (size_t q = 0; q < m; ++q) {
        if (sup[q]) continue;
        keep_flag[idx[q]] = 1;
        const YoloCand& ci = candidates[idx[q]];
        for (size_t r = q + 1; r < m; ++r) {
          if (sup[r]) continue;
          const YoloCand& cj = candidates[idx[r]];
          float inter_w = std::max(0.0f, std::min(ci.x2, cj.x2) - std::max(ci.x1, cj.x1));
          if (inter_w <= 0.0f) continue;
          float inter_h = std::max(0.0f, std::min(ci.y2, cj.y2) - std::max(ci.y1, cj.y1));
          float inter_area = inter_w * inter_h;
          float union_area = areas[q] + areas[r] - inter_area;
          float iou = (union_area > 0.0f) ? (inter_area / union_area) : 0.0f;
          if (iou > iou_thr) sup[r] = 1;
        }
      }
    }
    for (size_t i = 0; i < nc_total; ++i) {
      if (keep_flag[i]) {
        kept.push_back(candidates[i]);
        if (max_det > 0 && kept.size() >= (size_t)max_det) break;
      }
    }
  }
  auto t_after_nms = std::chrono::high_resolution_clock::now();

  if (filter_nested && !need_masks && kept.size() > 1) {
    int n_k = (int)kept.size();
    std::vector<float> area(n_k);
    std::vector<int> valid;
    valid.reserve(n_k);
    for (int j = 0; j < n_k; ++j) {
      area[j] = std::max(0.0f, kept[j].x2 - kept[j].x1) * std::max(0.0f, kept[j].y2 - kept[j].y1);
      if (kept[j].score >= 0.50f && area[j] > 0.0f) valid.push_back(j);
    }
    if (!valid.empty()) {
      std::vector<char> k_fl(n_k, 1);
      for (int i = 0; i < n_k; ++i) {
        float ai = area[i];
        if (ai <= 0.0f) continue;
        for (size_t q = 0; q < valid.size(); ++q) {
          int c = valid[q];
          if (c == i) continue;
          if (!(area[c] < ai * 0.70f)) continue;
          if (!(kept[c].x2 > kept[i].x1 && kept[c].x1 < kept[i].x2 &&
                kept[c].y2 > kept[i].y1 && kept[c].y1 < kept[i].y2)) continue;
          float iw = std::min(kept[i].x2, kept[c].x2) - std::max(kept[i].x1, kept[c].x1);
          float ih = std::min(kept[i].y2, kept[c].y2) - std::max(kept[i].y1, kept[c].y1);
          float inter = std::max(0.0f, iw) * std::max(0.0f, ih);
          if (inter / area[c] >= 0.85f) {
            k_fl[i] = 0;
            break;
          }
        }
      }
      std::vector<YoloCand> filtered;
      filtered.reserve(n_k);
      for (int i = 0; i < n_k; ++i) {
        if (k_fl[i]) filtered.push_back(kept[i]);
      }
      kept.swap(filtered);
    }
  }

  // Gather mask coefficients / keypoints for kept detections of the generic layout.
  for (size_t i = 0; i < kept.size(); ++i) {
    int a = kept[i].anchor;
    if (a < 0) continue;
    if (is_seg && kept[i].mask_coeffs.empty()) {
      kept[i].mask_coeffs.resize(num_mask_coeffs);
      for (int m = 0; m < num_mask_coeffs; ++m) {
        kept[i].mask_coeffs[m] = !is_transposed ? data0[(size_t)(4 + num_classes + m) * num_anchors + a] :
                                                  data0[(size_t)a * num_features + 4 + num_classes + m];
      }
    }
    if (is_pose && kept[i].keypoints.empty()) {
      kept[i].keypoints.resize(51);
      for (int k = 0; k < 51; ++k) {
        kept[i].keypoints[k] = !is_transposed ? data0[(size_t)(5 + k) * num_anchors + a] :
                                                data0[(size_t)a * num_features + 5 + k];
      }
    }
  }

  double gain = 1.0;
  double pad_x = 0.0;
  double pad_y = 0.0;
  if (has_pre_gain) {
    gain = pre_gain;
    pad_x = pre_pad_x;
    pad_y = pre_pad_y;
  } else {
    gain = std::min((double)in_w / orig_w, (double)in_h / orig_h);
    pad_x = ((double)in_w - orig_w * gain) / 2.0;
    pad_y = ((double)in_h - orig_h * gain) / 2.0;
  }

  int num_kept = (int)kept.size();
  Rcpp::NumericMatrix boxes(num_kept, 4);
  Rcpp::NumericVector scores(num_kept);
  Rcpp::IntegerVector class_ids(num_kept);
  Rcpp::NumericVector angles(num_kept);
  Rcpp::NumericMatrix corners_mat(num_kept, is_obb ? 8 : 0);

  bool has_kpts = false;
  for (int i = 0; i < num_kept; ++i) {
    if (!kept[i].keypoints.empty()) {
      has_kpts = true;
      break;
    }
  }

  Rcpp::NumericMatrix keypoints_mat(num_kept, has_kpts ? 51 : 0);

  for (int i = 0; i < num_kept; ++i) {
    double x1 = (kept[i].x1 - pad_x) / gain;
    double y1 = (kept[i].y1 - pad_y) / gain;
    double x2 = (kept[i].x2 - pad_x) / gain;
    double y2 = (kept[i].y2 - pad_y) / gain;

    boxes(i, 0) = std::max(0.0, std::min(orig_w, x1));
    boxes(i, 1) = std::max(0.0, std::min(orig_h, y1));
    boxes(i, 2) = std::max(0.0, std::min(orig_w, x2));
    boxes(i, 3) = std::max(0.0, std::min(orig_h, y2));
    scores[i] = kept[i].score;
    class_ids[i] = kept[i].class_id;
    angles[i] = kept[i].angle;

    if (is_obb) {
      for (int c = 0; c < 4; ++c) {
        double cx_orig = (kept[i].x_corners[c] - pad_x) / gain;
        double cy_orig = (kept[i].y_corners[c] - pad_y) / gain;
        corners_mat(i, c * 2 + 0) = std::max(0.0, std::min(orig_w, cx_orig));
        corners_mat(i, c * 2 + 1) = std::max(0.0, std::min(orig_h, cy_orig));
      }
    }

    if (has_kpts && kept[i].keypoints.size() >= 51) {
      for (int k = 0; k < 17; ++k) {
        float kx = kept[i].keypoints[k * 3 + 0];
        float ky = kept[i].keypoints[k * 3 + 1];
        float kconf = kept[i].keypoints[k * 3 + 2];
        double x_orig = (kx - pad_x) / gain;
        double y_orig = (ky - pad_y) / gain;
        keypoints_mat(i, k * 3 + 0) = std::max(0.0, std::min(orig_w, x_orig));
        keypoints_mat(i, k * 3 + 1) = std::max(0.0, std::min(orig_h, y_orig));
        keypoints_mat(i, k * 3 + 2) = kconf;
      }
    }
  }

  int ow = (int)std::round(orig_w);
  int oh = (int)std::round(orig_h);
  Rcpp::IntegerMatrix labels;
  Rcpp::LogicalMatrix mask;
  Rcpp::NumericMatrix seg_stats;
  Rcpp::NumericMatrix heatmap_mat;
  Rcpp::NumericMatrix energy_mat;
  Rcpp::NumericVector raw_proto;
  Rcpp::NumericMatrix embeddings_mat;

  if (return_features) {
    heatmap_mat = Rcpp::NumericMatrix(ow, oh);
    energy_mat = Rcpp::NumericMatrix(ow, oh);
    embeddings_mat = Rcpp::NumericMatrix(num_kept, is_seg ? 32 : 0);
    if (is_seg && num_kept > 0) {
      for (int i = 0; i < num_kept; ++i) {
        int m_max = (int)std::min((size_t)32, kept[i].mask_coeffs.size());
        for (int m = 0; m < m_max; ++m) {
          embeddings_mat(i, m) = (double)kept[i].mask_coeffs[m];
        }
      }
    }
    if (is_seg) {
      Rcpp::CharacterVector dim_names(32);
      for (int m = 0; m < 32; ++m) {
        dim_names[m] = "dim_" + std::to_string(m + 1);
      }
      embeddings_mat.attr("dimnames") = Rcpp::List::create(R_NilValue, dim_names);
    }
  }

  std::vector<float> proto_conv;
  if (is_seg) {
    seg_stats = Rcpp::NumericMatrix(num_kept, 8);
    std::fill(seg_stats.begin(), seg_stats.end(), NA_REAL);
    if (need_masks) {
      // Video loops pass the same (width x height) buffer on every frame: it is cleared and
      // filled in place, so no new full-frame matrix is allocated per frame (which would
      // trigger frequent R garbage collections). Any other size falls back to a new matrix.
      bool reused = false;
      if (labels_buffer.isNotNull()) {
        Rcpp::IntegerMatrix buf(labels_buffer.get());
        if (buf.nrow() == ow && buf.ncol() == oh) {
          std::fill(buf.begin(), buf.end(), 0);
          labels = buf;
          reused = true;
        }
      }
      if (!reused) labels = Rcpp::IntegerMatrix(ow, oh);
    }

    OrtTensorTypeAndShapeInfo* shape_info1 = NULL;
    (void)ort->GetTensorTypeAndShape(out_tensors[1], &shape_info1);
    size_t dims1_cnt = 0;
    (void)ort->GetDimensionsCount(shape_info1, &dims1_cnt);
    std::vector<int64_t> dims1(dims1_cnt);
    (void)ort->GetDimensions(shape_info1, dims1.data(), dims1_cnt);
    ONNXTensorElementDataType out_elem_type1 = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
    (void)ort->GetTensorElementType(shape_info1, &out_elem_type1);
    ort->ReleaseTensorTypeAndShapeInfo(shape_info1);

    int proto_h = (dims1_cnt >= 4) ? (int)dims1[2] : ((dims1_cnt >= 3) ? (int)dims1[1] : 160);
    int proto_w = (dims1_cnt >= 4) ? (int)dims1[3] : ((dims1_cnt >= 3) ? (int)dims1[2] : 160);
    const size_t proto_plane = (size_t)proto_w * proto_h;
    const size_t proto_total = 32 * proto_plane;
    float scale_proto_y = (float)proto_h / (float)in_h;
    float scale_proto_x = (float)proto_w / (float)in_w;

    float* proto_data = NULL;
    if (out_elem_type1 == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
      const uint16_t* raw_p16 = NULL;
      (void)ort->GetTensorMutableData(out_tensors[1], (void**)&raw_p16);
      proto_conv.resize(proto_total);
      #pragma omp parallel for schedule(static) if(proto_total > 10000)
      for (int p = 0; p < (int)proto_total; ++p) {
        proto_conv[p] = half_to_float(raw_p16[p]);
      }
      proto_data = proto_conv.data();
    } else {
      (void)ort->GetTensorMutableData(out_tensors[1], (void**)&proto_data);
    }

    if (return_features) {
      // 1. Raw Proto-Feature Tensor [proto_w, proto_h, 32]
      raw_proto = Rcpp::NumericVector(proto_total);
      double* rp_ptr = REAL(raw_proto);
      #pragma omp parallel for schedule(static) if(proto_total > 10000)
      for (int p = 0; p < (int)proto_total; ++p) {
        rp_ptr[p] = (double)proto_data[p];
      }
      raw_proto.attr("dim") = Rcpp::IntegerVector::create(proto_w, proto_h, 32);

      // 2. Convolutional Prototype Energy Map [ow, oh] (L2 norm across 32 channels)
      std::vector<float> proto_energy(proto_plane, 0.0f);
      float min_e = 1e9f, max_e = -1e9f;
      for (size_t p = 0; p < proto_plane; ++p) {
        float sum_sq = 0.0f;
        for (int m = 0; m < 32; ++m) {
          float v = proto_data[(size_t)m * proto_plane + p];
          sum_sq += v * v;
        }
        float e = std::sqrt(sum_sq);
        proto_energy[p] = e;
        if (e < min_e) min_e = e;
        if (e > max_e) max_e = e;
      }
      float e_range = (max_e - min_e > 1e-6f) ? (max_e - min_e) : 1.0f;

      #pragma omp parallel for schedule(dynamic, 16) if(oh > 100)
      for (int oy = 0; oy < oh; ++oy) {
        float can_y = ((float)oy + 0.5f) * (float)gain + (float)pad_y;
        float proto_y = (can_y * scale_proto_y) - 0.5f;
        int y0 = (int)std::floor(proto_y);
        int y1 = y0 + 1;
        float wy = proto_y - (float)y0;
        int cy0 = std::max(0, std::min(proto_h - 1, y0));
        int cy1 = std::max(0, std::min(proto_h - 1, y1));

        for (int ox = 0; ox < ow; ++ox) {
          float can_x = ((float)ox + 0.5f) * (float)gain + (float)pad_x;
          float proto_x = (can_x * scale_proto_x) - 0.5f;
          int x0 = (int)std::floor(proto_x);
          int x1 = x0 + 1;
          float wx = proto_x - (float)x0;
          int cx0 = std::max(0, std::min(proto_w - 1, x0));
          int cx1 = std::max(0, std::min(proto_w - 1, x1));

          float e00 = proto_energy[(size_t)cy0 * proto_w + cx0];
          float e10 = proto_energy[(size_t)cy0 * proto_w + cx1];
          float e01 = proto_energy[(size_t)cy1 * proto_w + cx0];
          float e11 = proto_energy[(size_t)cy1 * proto_w + cx1];

          float eval = (1.0f - wx) * (1.0f - wy) * e00 +
                       wx * (1.0f - wy) * e10 +
                       (1.0f - wx) * wy * e01 +
                       wx * wy * e11;

          float norm_val = (eval - min_e) / e_range;
          if (norm_val < 0.0f) norm_val = 0.0f;
          if (norm_val > 1.0f) norm_val = 1.0f;
          energy_mat(ox, oy) = (double)norm_val;
        }
      }
    }

    if (num_kept > 0) {
      int* lbl_ptr = (need_masks && labels.size() > 0) ? INTEGER(labels) : NULL;
      double* hm_ptr = (return_features && heatmap_mat.size() > 0) ? REAL(heatmap_mat) : NULL;
      std::vector<float> inst_proto(proto_plane, 0.0f);
      std::vector<std::pair<double, double>> bnd_pts;
      bnd_pts.reserve(512);

      double step_x = 1.0 / ((double)gain * (double)scale_proto_x);
      double step_y = 1.0 / ((double)gain * (double)scale_proto_y);
      double step_avg = 0.5 * (step_x + step_y);
      double cell_area = step_x * step_y;

      // Instances are decoded in parallel (each thread owns its prototype/boundary scratch).
      // Overlapping pixels keep the label of the highest-scoring instance (kept[] is in
      // descending score order, so the smallest label wins), written with an atomic min.
      // With return_features the heatmap max-reduction keeps the loop serial over
      // instances (rows are still parallel inside each instance).
      const bool par_inst = !return_features && num_kept > 1;
      #pragma omp parallel for schedule(dynamic, 1) if(par_inst) firstprivate(inst_proto, bnd_pts)
      for (int i = 0; i < num_kept; ++i) {
        if (kept[i].mask_coeffs.empty()) continue;
        int ox1 = std::max(0, (int)std::floor(boxes(i, 0)));
        int oy1 = std::max(0, (int)std::floor(boxes(i, 1)));
        int ox2 = std::min(ow - 1, (int)std::ceil(boxes(i, 2)));
        int oy2 = std::min(oh - 1, (int)std::ceil(boxes(i, 3)));
        if (ox1 > ox2 || oy1 > oy2) continue;

        // Compute prototype space bounding box [px_min..px_max, py_min..py_max]
        float px_start = ((((float)ox1 + 0.5f) * (float)gain + (float)pad_x) * scale_proto_x) - 0.5f;
        float px_end   = ((((float)ox2 + 0.5f) * (float)gain + (float)pad_x) * scale_proto_x) - 0.5f;
        float py_start = ((((float)oy1 + 0.5f) * (float)gain + (float)pad_y) * scale_proto_y) - 0.5f;
        float py_end   = ((((float)oy2 + 0.5f) * (float)gain + (float)pad_y) * scale_proto_y) - 0.5f;
        int px_min = std::max(0, std::min(proto_w - 1, (int)std::floor(px_start)));
        int px_max = std::max(0, std::min(proto_w - 1, (int)std::floor(px_end) + 1));
        int py_min = std::max(0, std::min(proto_h - 1, (int)std::floor(py_start)));
        int py_max = std::max(0, std::min(proto_h - 1, (int)std::floor(py_end) + 1));

        // Zero only the ROI in inst_proto
        for (int py = py_min; py <= py_max; ++py) {
          std::memset(inst_proto.data() + (size_t)py * proto_w + px_min, 0, (size_t)(px_max - px_min + 1) * sizeof(float));
        }

        // 1. Precompute linear combination of 32 prototype channels ONLY within box [px_min..px_max, py_min..py_max]
        for (int m = 0; m < 32; ++m) {
          float coeff = kept[i].mask_coeffs[m];
          if (std::abs(coeff) < 1e-7f) continue;
          const float* p_plane = proto_data + (size_t)m * proto_plane;
          for (int py = py_min; py <= py_max; ++py) {
            float* dst_row = inst_proto.data() + (size_t)py * proto_w;
            const float* src_row = p_plane + (size_t)py * proto_w;
            #pragma omp simd
            for (int px = px_min; px <= px_max; ++px) {
              dst_row[px] += coeff * src_row[px];
            }
          }
        }

        // Fast O(ROI) morphological metrics directly from prototype mask
        int fg_count = 0;
        double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_yy = 0.0, sum_xy = 0.0;
        double perim = 0.0;
        bnd_pts.clear();
        for (int py = py_min; py <= py_max; ++py) {
          const float* r_cur = inst_proto.data() + (size_t)py * proto_w;
          const float* r_up  = (py > py_min) ? (r_cur - proto_w) : NULL;
          const float* r_dn  = (py < py_max) ? (r_cur + proto_w) : NULL;
          double oy_c = (((double)py + 0.5) / (double)scale_proto_y - (double)pad_y) / (double)gain;
          oy_c = std::max((double)oy1, std::min((double)oy2, oy_c));

          for (int px = px_min; px <= px_max; ++px) {
            if (r_cur[px] > 0.0f) {
              fg_count++;
              double ox_c = (((double)px + 0.5) / (double)scale_proto_x - (double)pad_x) / (double)gain;
              ox_c = std::max((double)ox1, std::min((double)ox2, ox_c));
              sum_x += ox_c;
              sum_y += oy_c;
              sum_xx += ox_c * ox_c;
              sum_yy += oy_c * oy_c;
              sum_xy += ox_c * oy_c;

              bool b_up = (!r_up || r_up[px] <= 0.0f);
              bool b_dn = (!r_dn || r_dn[px] <= 0.0f);
              bool b_lf = (px == px_min || r_cur[px - 1] <= 0.0f);
              bool b_rt = (px == px_max || r_cur[px + 1] <= 0.0f);
              if (b_up || b_dn || b_lf || b_rt) {
                bnd_pts.push_back({ox_c, oy_c});
                int n_exp = (int)b_up + (int)b_dn + (int)b_lf + (int)b_rt;
                perim += step_avg * (0.75 + 0.20 * n_exp);
              }
            }
          }
        }

        if (fg_count > 0) {
          double n_d = (double)fg_count;
          double area = n_d * cell_area;
          double cx = sum_x / n_d;
          double cy = sum_y / n_d;
          double mu20 = (sum_xx / n_d) - cx * cx + (step_x * step_x) / 12.0;
          double mu02 = (sum_yy / n_d) - cy * cy + (step_y * step_y) / 12.0;
          double mu11 = (sum_xy / n_d) - cx * cy;
          double common = std::sqrt((mu20 - mu02) * (mu20 - mu02) + 4.0 * mu11 * mu11);
          double lambda1 = std::max(1e-9, 0.5 * (mu20 + mu02 + common));
          double lambda2 = std::max(1e-9, 0.5 * (mu20 + mu02 - common));
          double theta = 0.5 * std::atan2(2.0 * mu11, mu20 - mu02);
          double cos_t = std::cos(theta);
          double sin_t = std::sin(theta);

          double min_maj = 1e18, max_maj = -1e18;
          double min_min = 1e18, max_min = -1e18;
          double r_sum = 0.0;
          for (const auto& pt : bnd_pts) {
            double dx = pt.first - cx;
            double dy = pt.second - cy;
            r_sum += std::sqrt(dx * dx + dy * dy);
            double pmaj = dx * cos_t + dy * sin_t;
            double pmin = -dx * sin_t + dy * cos_t;
            if (pmaj < min_maj) min_maj = pmaj;
            if (pmaj > max_maj) max_maj = pmaj;
            if (pmin < min_min) min_min = pmin;
            if (pmin > max_min) max_min = pmin;
          }
          double r_mean = bnd_pts.empty() ? 0.0 : (r_sum / (double)bnd_pts.size());
          double len_val = bnd_pts.empty() ? step_avg : (max_maj - min_maj + step_avg);
          double wid_val = bnd_pts.empty() ? step_avg : (max_min - min_min + step_avg);
          if (len_val < wid_val) std::swap(len_val, wid_val);
          double circ = (perim > 1e-6) ? std::min(1.0, (4.0 * 3.14159265358979323846 * area) / (perim * perim)) : NA_REAL;
          double ecc  = (lambda1 > 1e-9) ? std::sqrt(std::max(0.0, 1.0 - lambda2 / lambda1)) : 0.0;
          double ar   = (wid_val > 1e-6) ? (len_val / wid_val) : NA_REAL;

          // Columns: 0=area, 1=perimeter, 2=radius_mean, 3=length, 4=width, 5=circularity, 6=eccentricity, 7=asp_ratio
          seg_stats(i, 0) = area;
          seg_stats(i, 1) = perim;
          seg_stats(i, 2) = r_mean;
          seg_stats(i, 3) = len_val;
          seg_stats(i, 4) = wid_val;
          seg_stats(i, 5) = circ;
          seg_stats(i, 6) = ecc;
          seg_stats(i, 7) = ar;
        }

        if (need_masks || return_features) {
          // Precompute continuous bilinear x-sampling LUT for this bounding box
          int span_x = ox2 - ox1 + 1;
          std::vector<int> cx0_tab(span_x);
          std::vector<int> cx1_tab(span_x);
          std::vector<float> wx_tab(span_x);
          for (int k = 0; k < span_x; ++k) {
            int ox = ox1 + k;
            float can_x = ((float)ox + 0.5f) * (float)gain + (float)pad_x;
            float proto_x = (can_x * scale_proto_x) - 0.5f;
            int x0 = (int)std::floor(proto_x);
            int x1 = x0 + 1;
            wx_tab[k] = proto_x - (float)x0;
            cx0_tab[k] = std::max(0, std::min(proto_w - 1, x0));
            cx1_tab[k] = std::max(0, std::min(proto_w - 1, x1));
          }

          int inst_label = i + 1;
          float inst_score = kept[i].score;

          // 2. High-speed multi-threaded continuous bilinear interpolation on the original image grid
          // Only parallelize rows when the enclosing per-instance loop is running
          // serially. Both regions active at once oversubscribes the machine whenever
          // OMP_MAX_ACTIVE_LEVELS > 1 (threads x threads workers for one image).
          #pragma omp parallel for schedule(dynamic, 8) if(!par_inst && (oy2 - oy1 > 16))
          for (int oy = oy1; oy <= oy2; ++oy) {
            float can_y = ((float)oy + 0.5f) * (float)gain + (float)pad_y;
            float proto_y = (can_y * scale_proto_y) - 0.5f;
            int y0 = (int)std::floor(proto_y);
            int y1 = y0 + 1;
            float wy = proto_y - (float)y0;
            int cy0 = std::max(0, std::min(proto_h - 1, y0));
            int cy1 = std::max(0, std::min(proto_h - 1, y1));

            const float* row0 = inst_proto.data() + (size_t)cy0 * proto_w;
            const float* row1 = inst_proto.data() + (size_t)cy1 * proto_w;
            float one_minus_wy = 1.0f - wy;
            size_t row_offset = (size_t)oy * ow;

            for (int k = 0; k < span_x; ++k) {
              int ox = ox1 + k;
              int cx0 = cx0_tab[k];
              int cx1 = cx1_tab[k];
              float wx = wx_tab[k];

              float v00 = row0[cx0];
              float v10 = row0[cx1];
              float v01 = row1[cx0];
              float v11 = row1[cx1];

              float val = (1.0f - wx) * one_minus_wy * v00 +
                          wx * one_minus_wy * v10 +
                          (1.0f - wx) * wy * v01 +
                          wx * wy * v11;

              if (need_masks && lbl_ptr && val > 0.0f) {
                int* cell = lbl_ptr + row_offset + ox;
                int cur = __atomic_load_n(cell, __ATOMIC_RELAXED);
                while ((cur == 0 || cur > inst_label) &&
                       !__atomic_compare_exchange_n(cell, &cur, inst_label, true,
                                                    __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                }
              }

              if (return_features && hm_ptr) {
                float prob = 1.0f / (1.0f + std::exp(-val));
                double act = (double)(prob * inst_score);
                size_t pixel_idx = row_offset + ox;
                if (act > hm_ptr[pixel_idx]) {
                  hm_ptr[pixel_idx] = act;
                }
              }
            }
          }
        }
      }
    }

    if (return_features && num_kept == 0) {
      for (int oy = 0; oy < oh; ++oy) {
        for (int ox = 0; ox < ow; ++ox) {
          heatmap_mat(ox, oy) = energy_mat(ox, oy);
        }
      }
    }
  }

  if (!is_seg && return_features && num_kept > 0) {
    for (int i = 0; i < num_kept; ++i) {
      double x1 = boxes(i, 0), y1 = boxes(i, 1);
      double x2 = boxes(i, 2), y2 = boxes(i, 3);
      double cx = (x1 + x2) / 2.0;
      double cy = (y1 + y2) / 2.0;
      double bw = std::max(2.0, x2 - x1);
      double bh = std::max(2.0, y2 - y1);
      double sx = bw / 3.0;
      double sy = bh / 3.0;
      double inv_2sx2 = 1.0 / (2.0 * sx * sx);
      double inv_2sy2 = 1.0 / (2.0 * sy * sy);
      double sc = scores[i];

      int ix1 = std::max(0, (int)std::floor(x1));
      int iy1 = std::max(0, (int)std::floor(y1));
      int ix2 = std::min(ow - 1, (int)std::ceil(x2));
      int iy2 = std::min(oh - 1, (int)std::ceil(y2));

      for (int oy = iy1; oy <= iy2; ++oy) {
        double dy = (double)oy - cy;
        double dy2_term = dy * dy * inv_2sy2;
        for (int ox = ix1; ox <= ix2; ++ox) {
          double dx = (double)ox - cx;
          double g = sc * std::exp(-(dx * dx * inv_2sx2 + dy2_term));
          if (g > heatmap_mat(ox, oy)) {
            heatmap_mat(ox, oy) = g;
          }
        }
      }
    }
  }

  for (size_t i = 0; i < num_outputs; ++i) ort->ReleaseValue(out_tensors[i]);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  // Stage timings (ms) returned to R: session lookup, pre-processing, ONNX run,
  // decoding/NMS and post-processing (masks, labels). Used by benchmarks.
  auto t_after_all = std::chrono::high_resolution_clock::now();
  Rcpp::NumericVector timing_ms = Rcpp::NumericVector::create(
    Rcpp::Named("session") = std::chrono::duration<double, std::milli>(t_after_session - t_start_all).count(),
    Rcpp::Named("preprocess") = std::chrono::duration<double, std::milli>(t_after_preproc - t_after_session).count(),
    Rcpp::Named("inference") = std::chrono::duration<double, std::milli>(t_after_run - t_after_preproc).count(),
    Rcpp::Named("decode_nms") = std::chrono::duration<double, std::milli>(t_after_nms - t_after_run).count(),
    Rcpp::Named("postprocess") = std::chrono::duration<double, std::milli>(t_after_all - t_after_nms).count());

  if (std::getenv("PLIMAN_YOLO_PROFILE") != NULL) {
    double ms_sess = std::chrono::duration<double, std::milli>(t_after_session - t_start_all).count();
    double ms_prep = std::chrono::duration<double, std::milli>(t_after_preproc - t_after_session).count();
    double ms_run  = std::chrono::duration<double, std::milli>(t_after_run - t_after_preproc).count();
    double ms_nms  = std::chrono::duration<double, std::milli>(t_after_nms - t_after_run).count();
    double ms_post = std::chrono::duration<double, std::milli>(t_after_all - t_after_nms).count();
    double ms_tot  = std::chrono::duration<double, std::milli>(t_after_all - t_start_all).count();
    static int profile_cnt = 0;
    static double tot_sess = 0, tot_prep = 0, tot_run = 0, tot_nms = 0, tot_post = 0, tot_all = 0;
    profile_cnt++;
    tot_sess += ms_sess; tot_prep += ms_prep; tot_run += ms_run; tot_nms += ms_nms; tot_post += ms_post; tot_all += ms_tot;
    if (profile_cnt % 50 == 0) {
      Rprintf("[YOLO Profiler %d frames] sess: %.2fms | prep: %.2fms | run: %.2fms | nms: %.2fms | post: %.2fms | TOT: %.2fms\n",
              profile_cnt, tot_sess / profile_cnt, tot_prep / profile_cnt, tot_run / profile_cnt,
              tot_nms / profile_cnt, tot_post / profile_cnt, tot_all / profile_cnt);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("boxes") = boxes,
    Rcpp::Named("scores") = scores,
    Rcpp::Named("class_ids") = class_ids,
    Rcpp::Named("angles") = is_obb ? Rcpp::wrap(angles) : R_NilValue,
    Rcpp::Named("corners") = is_obb ? Rcpp::wrap(corners_mat) : R_NilValue,
    Rcpp::Named("labels") = need_masks ? Rcpp::wrap(labels) : R_NilValue,
    Rcpp::Named("mask") = need_masks ? Rcpp::wrap(mask) : R_NilValue,
    Rcpp::Named("seg_stats") = is_seg ? Rcpp::wrap(seg_stats) : R_NilValue,
    Rcpp::Named("is_seg") = is_seg,
    Rcpp::Named("keypoints") = keypoints_mat,
    Rcpp::Named("heatmap") = return_features ? Rcpp::wrap(heatmap_mat) : R_NilValue,
    Rcpp::Named("feature_energy") = (return_features && is_seg) ? Rcpp::wrap(energy_mat) : R_NilValue,
    Rcpp::Named("feature_map") = (return_features && is_seg) ? Rcpp::wrap(raw_proto) : R_NilValue,
    Rcpp::Named("embeddings") = return_features ? Rcpp::wrap(embeddings_mat) : R_NilValue,
    Rcpp::Named("timing_ms") = timing_ms
  );
}

// Crops a tile [x0, x0+cw) x [y0, y0+ch) from an image array without leaving C++.
// Supports interleaved raw frames [3, W, H] (video buffers) and planar arrays
// [W, H, C] / [W, H] stored as raw or double (pliman `image` data).
static SEXP crop_image_tile(SEXP img, int x0, int y0, int cw, int ch) {
  SEXP dim_attr = Rf_getAttrib(img, R_DimSymbol);
  int nd = Rf_length(dim_attr);
  const int* d = INTEGER(dim_attr);
  bool interleaved = (nd == 3 && d[0] == 3 && TYPEOF(img) == RAWSXP);
  int W = interleaved ? d[1] : d[0];
  int H = interleaved ? d[2] : d[1];
  int C = interleaved ? 3 : (nd >= 3 ? d[2] : 1);
  (void)H;
  SEXP out;
  if (interleaved) {
    out = PROTECT(Rf_allocVector(RAWSXP, (R_xlen_t)3 * cw * ch));
    const Rbyte* src = RAW(img);
    Rbyte* dst = RAW(out);
    #pragma omp parallel for schedule(static) if((size_t)cw * ch > 65536)
    for (int y = 0; y < ch; ++y) {
      std::memcpy(dst + (size_t)y * 3 * cw, src + ((size_t)(y0 + y) * W + x0) * 3, (size_t)3 * cw);
    }
    SEXP od = PROTECT(Rf_allocVector(INTSXP, 3));
    INTEGER(od)[0] = 3; INTEGER(od)[1] = cw; INTEGER(od)[2] = ch;
    Rf_setAttrib(out, R_DimSymbol, od);
    UNPROTECT(2);
    return out;
  }
  bool is_raw = (TYPEOF(img) == RAWSXP);
  out = PROTECT(Rf_allocVector(is_raw ? RAWSXP : REALSXP, (R_xlen_t)cw * ch * C));
  const size_t src_plane = (size_t)W * (size_t)d[1];
  const size_t dst_plane = (size_t)cw * ch;
  for (int c = 0; c < C; ++c) {
    #pragma omp parallel for schedule(static) if((size_t)cw * ch > 65536)
    for (int y = 0; y < ch; ++y) {
      size_t so = (size_t)c * src_plane + (size_t)(y0 + y) * W + x0;
      size_t dof = (size_t)c * dst_plane + (size_t)y * cw;
      if (is_raw) std::memcpy(RAW(out) + dof, RAW(img) + so, (size_t)cw);
      else std::memcpy(REAL(out) + dof, REAL(img) + so, (size_t)cw * sizeof(double));
    }
  }
  SEXP od = PROTECT(Rf_allocVector(INTSXP, nd >= 3 ? 3 : 2));
  INTEGER(od)[0] = cw; INTEGER(od)[1] = ch;
  if (nd >= 3) INTEGER(od)[2] = C;
  Rf_setAttrib(out, R_DimSymbol, od);
  UNPROTECT(2);
  return out;
}

// [[Rcpp::export]]
Rcpp::List run_yolo_tiles_cpp(
    SEXP img,
    Rcpp::IntegerVector tile_x,
    Rcpp::IntegerVector tile_y,
    int tile_w,
    int tile_h,
    double conf_threshold = 0.25,
    double iou_threshold = 0.45,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1,
    int target_size = 640,
    bool include_full = false,
    int full_target_size = 0,
    int max_nms = 30000,
    int max_det = 0
) {
  SEXP dim_attr = Rf_getAttrib(img, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 2) {
    Rcpp::stop("img must be a 2D/3D image array.");
  }
  if (TYPEOF(img) != RAWSXP && TYPEOF(img) != REALSXP) {
    Rcpp::stop("img must be stored as raw or double.");
  }
  const int* d = INTEGER(dim_attr);
  bool interleaved = (Rf_length(dim_attr) == 3 && d[0] == 3 && TYPEOF(img) == RAWSXP);
  int W = interleaved ? d[1] : d[0];
  int H = interleaved ? d[2] : d[1];
  if (tile_x.size() != tile_y.size()) Rcpp::stop("tile_x and tile_y must have the same length.");

  std::vector<double> bx1, by1, bx2, by2, bsc, bkp;
  std::vector<int> bcls, btile;
  int kp_cols = 0;
  std::vector<int> ran_tiles;

  auto collect = [&](Rcpp::List r, int tidx, double ox, double oy, double cw, double ch) {
    Rcpp::NumericMatrix b = r["boxes"];
    Rcpp::NumericVector sc = r["scores"];
    Rcpp::IntegerVector ci = r["class_ids"];
    Rcpp::NumericMatrix kp = r["keypoints"];
    int n = b.nrow();
    if (kp.ncol() > 0) kp_cols = kp.ncol();
    for (int i = 0; i < n; ++i) {
      bx1.push_back(std::max(0.0, std::min((double)W, b(i, 0) + ox)));
      by1.push_back(std::max(0.0, std::min((double)H, b(i, 1) + oy)));
      bx2.push_back(std::max(0.0, std::min((double)W, b(i, 2) + ox)));
      by2.push_back(std::max(0.0, std::min((double)H, b(i, 3) + oy)));
      bsc.push_back(sc[i]);
      bcls.push_back(ci[i]);
      btile.push_back(tidx);
      if (kp.ncol() > 0 && kp.nrow() == n) {
        for (int k = 0; k < kp.ncol(); ++k) {
          double v = kp(i, k);
          if (k % 3 == 0) v += ox;
          else if (k % 3 == 1) v += oy;
          bkp.push_back(v);
        }
      }
    }
    (void)cw; (void)ch;
  };

  if (include_full) {
    int fts = (full_target_size > 0) ? full_target_size : target_size;
    Rcpp::List r = run_yolo_cpp(img, (double)W, (double)H, conf_threshold, iou_threshold, model_path, lib_path,
                                num_threads, use_gpu, device_id, false, false, R_NilValue, fts, max_nms, max_det);
    collect(r, 0, 0.0, 0.0, W, H);
  }

  // Batched tile inference (OPTIMIZATION_PLAN 5.1). With a batch-dynamic export
  // (yolo_export(dynamic = TRUE)), B tiles are letterboxed into one [B, 3, S, S] tensor
  // and sent in a single Run; each tile's slice of the outputs is then handed to
  // run_yolo_cpp() (g_yolo_inject) and post-processed by exactly the code the per-tile
  // path uses. Default B is 8 under CUDA/TensorRT and 1 (off) elsewhere; override with
  // PLIMAN_YOLO_TILE_BATCH. Measured with a batch-dynamic yolo26n on 24 tiles of a
  // 3000 x 1688 image (GTX 1650 / i7, boxes equal within 2.4e-4 px for every B):
  //              B=1      B=4      B=8      B=16
  //   CUDA      0.42 s   0.36 s   0.35 s   0.35 s
  //   DirectML  0.43 s   0.78 s   0.56 s   0.49 s
  //   CPU       1.30 s   1.50 s   1.61 s   1.67 s
  // The distributed YOLO models have a fixed batch of 1 and always take the per-tile path.
  const int n_tiles = (int)tile_x.size();
  int tile_batch = 1;
  const OrtApi* ort_t = get_ort_api(lib_path);
  CachedSession cs_t = get_or_create_cached_session(ort_t, model_path, num_threads, use_gpu, device_id);
  const SessionMeta* meta_t = cs_t.meta;
  if (meta_t != NULL && meta_t->batch_dynamic && meta_t->in_names.size() == 1 &&
      (meta_t->in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT ||
       meta_t->in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16)) {
    tile_batch = (meta_t->is_gpu && (meta_t->provider == "cuda" || meta_t->provider == "tensorrt")) ? 8 : 1;
    const char* ev = std::getenv("PLIMAN_YOLO_TILE_BATCH");
    if (ev != NULL) {
      long v = std::strtol(ev, NULL, 10);
      if (v >= 1 && v <= 64) tile_batch = (int)v;
    }
  }
  const int S = (target_size > 0) ? target_size : 640;

  // Per-tile synchronous inference (also the fallback of a failed batch).
  auto run_tile_single = [&](int t) {
    int x0 = std::max(0, std::min(W - 1, (int)tile_x[t]));
    int y0 = std::max(0, std::min(H - 1, (int)tile_y[t]));
    int cw = std::max(1, std::min(tile_w, W - x0));
    int ch = std::max(1, std::min(tile_h, H - y0));
    SEXP tile = PROTECT(crop_image_tile(img, x0, y0, cw, ch));
    Rcpp::List r = run_yolo_cpp(tile, (double)cw, (double)ch, conf_threshold, iou_threshold, model_path, lib_path,
                                num_threads, use_gpu, device_id, false, false, R_NilValue, target_size, max_nms, max_det);
    UNPROTECT(1);
    collect(r, t + 1, (double)x0, (double)y0, cw, ch);
  };

  for (int t0 = 0; t0 < n_tiles; ) {
    const int b = std::min(tile_batch, n_tiles - t0);
    if (b < 2) {
      run_tile_single(t0);
      ++t0;
      if ((t0 & 7) == 0) Rcpp::checkUserInterrupt();
      continue;
    }

    Rcpp::List tiles(b);  // keeps the crops protected
    std::vector<int> tx0(b), ty0(b), tcw(b), tch(b), tow(b), toh(b);
    std::vector<double> tgain(b), tpx(b), tpy(b);
    const size_t per_in = (size_t)3 * S * S;
    std::vector<float> batch_in((size_t)b * per_in);
    std::vector<float> tmp;
    for (int k = 0; k < b; ++k) {
      const int t = t0 + k;
      tx0[k] = std::max(0, std::min(W - 1, (int)tile_x[t]));
      ty0[k] = std::max(0, std::min(H - 1, (int)tile_y[t]));
      tcw[k] = std::max(1, std::min(tile_w, W - tx0[k]));
      tch[k] = std::max(1, std::min(tile_h, H - ty0[k]));
      tiles[k] = crop_image_tile(img, tx0[k], ty0[k], tcw[k], tch[k]);
      // fresh buffer + cache: see the letterbox note in yolo_prefetch_cpp()
      tmp.clear();
      invalidate_yolo_preproc_cache();
      preprocess_yolo_to_float_vec(tiles[k], S, tmp, tow[k], toh[k], tgain[k], tpx[k], tpy[k]);
      std::memcpy(batch_in.data() + (size_t)k * per_in, tmp.data(), per_in * sizeof(float));
    }
    invalidate_yolo_preproc_cache();

    const int64_t in_shape[4] = { (int64_t)b, 3, (int64_t)S, (int64_t)S };
    OrtValue* in_t = NULL;
    std::vector<uint16_t> batch_fp16;
    if (meta_t->in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
      float_vec_to_half(batch_in, batch_fp16);
      (void)ort_t->CreateTensorWithDataAsOrtValue(cs_t.mem_info, batch_fp16.data(), batch_fp16.size() * sizeof(uint16_t),
                                                  in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &in_t);
    } else {
      (void)ort_t->CreateTensorWithDataAsOrtValue(cs_t.mem_info, batch_in.data(), batch_in.size() * sizeof(float),
                                                  in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_t);
    }
    const size_t n_out = meta_t->out_names.size();
    std::vector<OrtValue*> outs(n_out, (OrtValue*)NULL);
    OrtStatus* st = (in_t == NULL) ? ort_t->CreateStatus(ORT_FAIL, "input") :
      ort_t->Run(cs_t.session, NULL, meta_t->in_names.data(), (const OrtValue* const*)&in_t, 1,
                 meta_t->out_names.data(), n_out, outs.data());

    // Slice geometry of every output: [b, ...] -> b views of [1, ...].
    bool sliceable = (st == NULL);
    std::vector<std::vector<int64_t> > odims(n_out);
    std::vector<ONNXTensorElementDataType> otype(n_out, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT);
    std::vector<size_t> oper(n_out, 0);
    for (size_t o = 0; sliceable && o < n_out; ++o) {
      OrtTensorTypeAndShapeInfo* info = NULL;
      if (outs[o] == NULL || ort_t->GetTensorTypeAndShape(outs[o], &info) != NULL || info == NULL) { sliceable = false; break; }
      size_t nd = 0, cnt = 0;
      (void)ort_t->GetDimensionsCount(info, &nd);
      odims[o].assign(nd, 0);
      if (nd > 0) (void)ort_t->GetDimensions(info, odims[o].data(), nd);
      (void)ort_t->GetTensorElementType(info, &otype[o]);
      (void)ort_t->GetTensorShapeElementCount(info, &cnt);
      ort_t->ReleaseTensorTypeAndShapeInfo(info);
      if (nd < 1 || odims[o][0] != b || cnt % (size_t)b != 0 ||
          (otype[o] != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT && otype[o] != ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16)) {
        sliceable = false;
        break;
      }
      oper[o] = cnt / (size_t)b;
      odims[o][0] = 1;
    }

    if (!sliceable) {
      // The batched Run failed or produced something we cannot slice: per-tile path.
      if (st) ort_t->ReleaseStatus(st);
      for (size_t o = 0; o < n_out; ++o) if (outs[o]) ort_t->ReleaseValue(outs[o]);
      if (in_t) ort_t->ReleaseValue(in_t);
      for (int k = 0; k < b; ++k) run_tile_single(t0 + k);
      t0 += b;
      Rcpp::checkUserInterrupt();
      continue;
    }

    for (int k = 0; k < b; ++k) {
      g_yolo_inject.outputs.assign(n_out, (OrtValue*)NULL);
      for (size_t o = 0; o < n_out; ++o) {
        const size_t esz = (otype[o] == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) ? 2 : 4;
        void* base = NULL;
        (void)ort_t->GetTensorMutableData(outs[o], &base);
        (void)ort_t->CreateTensorWithDataAsOrtValue(cs_t.mem_info, (char*)base + (size_t)k * oper[o] * esz,
                                                    oper[o] * esz, odims[o].data(), odims[o].size(),
                                                    otype[o], &g_yolo_inject.outputs[o]);
      }
      g_yolo_inject.in_w = S;
      g_yolo_inject.in_h = S;
      g_yolo_inject.orig_w = tow[k];
      g_yolo_inject.orig_h = toh[k];
      g_yolo_inject.gain = tgain[k];
      g_yolo_inject.pad_x = tpx[k];
      g_yolo_inject.pad_y = tpy[k];
      g_yolo_inject.total_floats = per_in;
      g_yolo_inject.active = true;
      try {
        Rcpp::List r = run_yolo_cpp(tiles[k], (double)tcw[k], (double)tch[k], conf_threshold, iou_threshold,
                                    model_path, lib_path, num_threads, use_gpu, device_id, false, false,
                                    R_NilValue, target_size, max_nms, max_det);
        collect(r, t0 + k + 1, (double)tx0[k], (double)ty0[k], tcw[k], tch[k]);
      } catch (...) {
        // never leave views that point into this batch for an unrelated later call
        if (g_yolo_inject.active) {
          for (size_t o = 0; o < g_yolo_inject.outputs.size(); ++o)
            if (g_yolo_inject.outputs[o]) ort_t->ReleaseValue(g_yolo_inject.outputs[o]);
          g_yolo_inject.outputs.clear();
          g_yolo_inject.active = false;
        }
        for (size_t o = 0; o < n_out; ++o) if (outs[o]) ort_t->ReleaseValue(outs[o]);
        ort_t->ReleaseValue(in_t);
        throw;
      }
    }
    for (size_t o = 0; o < n_out; ++o) if (outs[o]) ort_t->ReleaseValue(outs[o]);
    ort_t->ReleaseValue(in_t);
    t0 += b;
    Rcpp::checkUserInterrupt();
  }

  int n = (int)bsc.size();
  Rcpp::NumericMatrix boxes(n, 4);
  for (int i = 0; i < n; ++i) {
    boxes(i, 0) = bx1[i]; boxes(i, 1) = by1[i]; boxes(i, 2) = bx2[i]; boxes(i, 3) = by2[i];
  }
  Rcpp::NumericMatrix kpm(n, (kp_cols > 0 && (int)bkp.size() == n * kp_cols) ? kp_cols : 0);
  if (kpm.ncol() > 0) {
    for (int i = 0; i < n; ++i) for (int k = 0; k < kp_cols; ++k) kpm(i, k) = bkp[(size_t)i * kp_cols + k];
  }
  return Rcpp::List::create(
    Rcpp::Named("boxes") = boxes,
    Rcpp::Named("scores") = Rcpp::wrap(bsc),
    Rcpp::Named("class_ids") = Rcpp::wrap(bcls),
    Rcpp::Named("tile_index") = Rcpp::wrap(btile),
    Rcpp::Named("keypoints") = kpm,
    Rcpp::Named("is_seg") = false,
    Rcpp::Named("n_tiles") = (int)tile_x.size()
  );
}

// [[Rcpp::export]]
Rcpp::NumericVector run_yolo_cls_cpp(
    Rcpp::NumericVector tensor_vec,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int64_t in_h = 224;
  int64_t in_w = 224;
  OrtTypeInfo* in_ti = NULL;
  (void)ort->SessionGetInputTypeInfo(session, 0, &in_ti);
  ONNXTensorElementDataType in_elem_type = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  if (in_ti) {
    const OrtTensorTypeAndShapeInfo* in_si = NULL;
    (void)ort->CastTypeInfoToTensorInfo(in_ti, &in_si);
    if (in_si) {
      (void)ort->GetTensorElementType(in_si, &in_elem_type);
      size_t in_dims_cnt = 0;
      (void)ort->GetDimensionsCount(in_si, &in_dims_cnt);
      if (in_dims_cnt >= 4) {
        std::vector<int64_t> in_dims(in_dims_cnt);
        (void)ort->GetDimensions(in_si, in_dims.data(), in_dims_cnt);
        if (in_dims[2] > 0) in_h = in_dims[2];
        if (in_dims[3] > 0) in_w = in_dims[3];
      }
    }
    ort->ReleaseTypeInfo(in_ti);
  }

  int64_t in_shape[4] = {1, 3, in_h, in_w};
  size_t total_floats = (size_t)(3 * in_h * in_w);
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);

  OrtValue* in_tensor = NULL;
  std::vector<uint16_t> in_fp16;
  if (in_elem_type == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    float_vec_to_half(input_vals, in_fp16);
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, in_fp16.data(), total_floats * sizeof(uint16_t),
      in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16, &in_tensor
    );
  } else {
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, input_vals.data(), total_floats * sizeof(float),
      in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
    );
  }

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t num_outputs = out_names.size();
  std::vector<OrtValue*> out_tensors(num_outputs, NULL);
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), num_outputs, out_tensors.data()
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("YOLO classification run failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info0 = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensors[0], &shape_info0);
  size_t dims0_cnt = 0;
  (void)ort->GetDimensionsCount(shape_info0, &dims0_cnt);
  std::vector<int64_t> dims0(dims0_cnt);
  (void)ort->GetDimensions(shape_info0, dims0.data(), dims0_cnt);
  ONNXTensorElementDataType out_elem_type0 = ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT;
  (void)ort->GetTensorElementType(shape_info0, &out_elem_type0);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info0);

  size_t total_out0 = 1;
  for (size_t d = 0; d < dims0_cnt; ++d) {
    if (dims0[d] > 0) total_out0 *= (size_t)dims0[d];
  }

  int num_classes = 1000;
  if (dims0_cnt == 2) {
    num_classes = (int)dims0[1];
  } else if (dims0_cnt == 1) {
    num_classes = (int)dims0[0];
  }

  float* data0 = NULL;
  std::vector<float> data0_conv;
  if (out_elem_type0 == ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT16) {
    const uint16_t* raw_p16 = NULL;
    (void)ort->GetTensorMutableData(out_tensors[0], (void**)&raw_p16);
    data0_conv.resize(num_classes);
    for (int c = 0; c < num_classes; ++c) data0_conv[c] = half_to_float(raw_p16[c]);
    data0 = data0_conv.data();
  } else {
    (void)ort->GetTensorMutableData(out_tensors[0], (void**)&data0);
  }

  float max_val = data0[0];
  for (int c = 1; c < num_classes; ++c) {
    if (data0[c] > max_val) max_val = data0[c];
  }

  double sum_exp = 0.0;
  std::vector<double> probs(num_classes);
  for (int c = 0; c < num_classes; ++c) {
    probs[c] = std::exp((double)(data0[c] - max_val));
    sum_exp += probs[c];
  }

  Rcpp::NumericVector res(num_classes);
  for (int c = 0; c < num_classes; ++c) {
    res[c] = (sum_exp > 0.0) ? (probs[c] / sum_exp) : 0.0;
  }

  for (size_t i = 0; i < num_outputs; ++i) ort->ReleaseValue(out_tensors[i]);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return res;
}

// [[Rcpp::export]]
Rcpp::NumericVector run_clip_vision_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w = 224,
    int in_h = 224,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int64_t in_shape[4] = {1, 3, in_h, in_w};
  size_t total_floats = (size_t)(3 * in_h * in_w);
  std::vector<float> input_vals;
  sexp_to_float(tensor_vec, input_vals, total_floats);
OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, input_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t num_outputs = out_names.size();
  std::vector<OrtValue*> out_tensors(num_outputs, NULL);
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), num_outputs, out_tensors.data()
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("CLIP vision run failed: " + msg);
  }

  int embed_idx = 0;
  for (size_t i = 0; i < out_names_str.size(); ++i) {
    if (out_names_str[i] == "image_embeds") {
      embed_idx = (int)i;
      break;
    }
  }

  OrtTensorTypeAndShapeInfo* shape_info0 = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensors[embed_idx], &shape_info0);
  size_t dims0_cnt = 0;
  (void)ort->GetDimensionsCount(shape_info0, &dims0_cnt);
  std::vector<int64_t> dims0(dims0_cnt);
  (void)ort->GetDimensions(shape_info0, dims0.data(), dims0_cnt);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info0);

  int embed_dim = (dims0_cnt >= 2) ? (int)dims0[dims0_cnt - 1] : 512;
  float* data0 = NULL;
  (void)ort->GetTensorMutableData(out_tensors[embed_idx], (void**)&data0);

  double norm_sq = 0.0;
  for (int i = 0; i < embed_dim; ++i) {
    norm_sq += ((double)data0[i]) * ((double)data0[i]);
  }
  double norm = std::sqrt(norm_sq);
  if (norm < 1e-12) norm = 1.0;

  Rcpp::NumericVector res(embed_dim);
  for (int i = 0; i < embed_dim; ++i) {
    res[i] = (double)data0[i] / norm;
  }

  for (size_t i = 0; i < num_outputs; ++i) ort->ReleaseValue(out_tensors[i]);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return res;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix run_clip_text_cpp(
    Rcpp::IntegerVector input_ids,
    int batch_size,
    int seq_len = 77,
    Rcpp::Nullable<Rcpp::IntegerVector> attention_mask = R_NilValue,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int64_t in_shape[2] = {(int64_t)batch_size, (int64_t)seq_len};
  size_t total_tokens = (size_t)(batch_size * seq_len);
  std::vector<int64_t> ids_vals(total_tokens);
  for (size_t i = 0; i < total_tokens; ++i) ids_vals[i] = (int64_t)input_ids[i];

  OrtValue* ids_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, ids_vals.data(), total_tokens * sizeof(int64_t),
    in_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &ids_tensor
  );

  std::vector<const char*> run_in_names;
  std::vector<const OrtValue*> run_in_tensors;
  run_in_names.push_back("input_ids");
  run_in_tensors.push_back(ids_tensor);

  OrtValue* mask_tensor = NULL;
  bool has_mask_in = false;
  for (size_t i = 0; i < in_names_str.size(); ++i) {
    if (in_names_str[i] == "attention_mask") {
      has_mask_in = true;
      break;
    }
  }

  if (has_mask_in) {
    std::vector<int64_t> mask_vals(total_tokens, 1LL);
    if (attention_mask.isNotNull()) {
      Rcpp::IntegerVector am(attention_mask.get());
      for (size_t i = 0; i < total_tokens && i < (size_t)am.size(); ++i) {
        mask_vals[i] = (int64_t)am[i];
      }
    }
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, mask_vals.data(), total_tokens * sizeof(int64_t),
      in_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &mask_tensor
    );
    run_in_names.push_back("attention_mask");
    run_in_tensors.push_back(mask_tensor);
  }

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t num_outputs = out_names.size();
  std::vector<OrtValue*> out_tensors(num_outputs, NULL);
  OrtStatus* status = ort->Run(
    session, run_options, run_in_names.data(), run_in_tensors.data(),
    run_in_names.size(), out_names.data(), num_outputs, out_tensors.data()
  );

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(ids_tensor);
    if (mask_tensor != NULL) ort->ReleaseValue(mask_tensor);
    Rcpp::stop("CLIP text run failed: " + msg);
  }

  int embed_idx = 0;
  for (size_t i = 0; i < out_names_str.size(); ++i) {
    if (out_names_str[i] == "text_embeds") {
      embed_idx = (int)i;
      break;
    }
  }

  OrtTensorTypeAndShapeInfo* shape_info0 = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensors[embed_idx], &shape_info0);
  size_t dims0_cnt = 0;
  (void)ort->GetDimensionsCount(shape_info0, &dims0_cnt);
  std::vector<int64_t> dims0(dims0_cnt);
  (void)ort->GetDimensions(shape_info0, dims0.data(), dims0_cnt);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info0);

  int embed_dim = (dims0_cnt >= 2) ? (int)dims0[dims0_cnt - 1] : 512;
  float* data0 = NULL;
  (void)ort->GetTensorMutableData(out_tensors[embed_idx], (void**)&data0);

  Rcpp::NumericMatrix res(batch_size, embed_dim);
  for (int b = 0; b < batch_size; ++b) {
    double norm_sq = 0.0;
    for (int d = 0; d < embed_dim; ++d) {
      double val = (double)data0[b * embed_dim + d];
      norm_sq += val * val;
    }
    double norm = std::sqrt(norm_sq);
    if (norm < 1e-12) norm = 1.0;
    for (int d = 0; d < embed_dim; ++d) {
      res(b, d) = (double)data0[b * embed_dim + d] / norm;
    }
  }

  for (size_t i = 0; i < num_outputs; ++i) ort->ReleaseValue(out_tensors[i]);
  ort->ReleaseValue(ids_tensor);
  if (mask_tensor != NULL) ort->ReleaseValue(mask_tensor);
  ort->ReleaseRunOptions(run_options);

  return res;
}

// [[Rcpp::export]]
Rcpp::List run_stardist_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    double orig_w,
    double orig_h,
    double prob_threshold = 0.5,
    double nms_threshold = 0.3,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  OrtTypeInfo* in_ti = NULL;
  (void)ort->SessionGetInputTypeInfo(session, 0, &in_ti);
  const OrtTensorTypeAndShapeInfo* in_si = NULL;
  (void)ort->CastTypeInfoToTensorInfo(in_ti, &in_si);
  size_t in_dims_cnt = 0;
  (void)ort->GetDimensionsCount(in_si, &in_dims_cnt);
  std::vector<int64_t> in_dims(in_dims_cnt);
  (void)ort->GetDimensions(in_si, in_dims.data(), in_dims_cnt);
  ort->ReleaseTypeInfo(in_ti);

  size_t total_floats = (size_t)tensor_vec.size();

  std::vector<float> input_vals;
  int64_t in_shape[4];

  if (in_dims_cnt == 4 && in_dims[3] == 1) {
    // NHWC format: [1, H, W, 1]
    in_shape[0] = 1; in_shape[1] = in_h; in_shape[2] = in_w; in_shape[3] = 1;
    size_t plane = (size_t)in_h * in_w;
    input_vals.resize(plane);
    if (total_floats >= 3 * plane) {
      for (size_t i = 0; i < plane; ++i) {
        input_vals[i] = 0.2989f * (float)tensor_vec[i] +
                        0.5870f * (float)tensor_vec[plane + i] +
                        0.1140f * (float)tensor_vec[2 * plane + i];
      }
    } else {
      for (size_t i = 0; i < plane && i < total_floats; ++i) {
        input_vals[i] = (float)tensor_vec[i];
      }
    }
  } else {
    // NCHW format: [1, C, H, W]
    int in_c = (total_floats == (size_t)in_h * in_w) ? 1 : 3;
    in_shape[0] = 1; in_shape[1] = in_c; in_shape[2] = in_h; in_shape[3] = in_w;
    sexp_to_float(tensor_vec, input_vals, total_floats);
  }

  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, input_vals.data(), input_vals.size() * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t num_outputs = out_names.size();
  std::vector<OrtValue*> out_tensors(num_outputs, NULL);
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), num_outputs, out_tensors.data()
  );



  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);
    Rcpp::stop("StarDist run failed: " + msg);
  }

  int prob_idx = 0;
  int dist_idx = 1;
  int num_rays = 32;
  int out_h = in_h;
  int out_w = in_w;
  bool dist_is_nhwc = false;

  for (size_t i = 0; i < num_outputs; ++i) {
    OrtTensorTypeAndShapeInfo* si = NULL;
    (void)ort->GetTensorTypeAndShape(out_tensors[i], &si);
    size_t d_cnt = 0;
    (void)ort->GetDimensionsCount(si, &d_cnt);
    std::vector<int64_t> d(d_cnt);
    (void)ort->GetDimensions(si, d.data(), d_cnt);
    ort->ReleaseTensorTypeAndShapeInfo(si);

    std::string o_name = (i < out_names_str.size()) ? out_names_str[i] : "";
    std::transform(o_name.begin(), o_name.end(), o_name.begin(), ::tolower);

    if (o_name.find("prob") != std::string::npos || (d_cnt == 4 && d[3] == 1)) {
      prob_idx = (int)i;
      if (d_cnt == 4) {
        out_h = (int)d[1];
        out_w = (int)d[2];
      }
    } else if (o_name.find("dist") != std::string::npos || (d_cnt == 4 && d[3] > 1)) {
      dist_idx = (int)i;
      if (d_cnt == 4) {
        if (d[3] > 1) {
          num_rays = (int)d[3];
          dist_is_nhwc = true;
          out_h = (int)d[1];
          out_w = (int)d[2];
        } else if (d[1] > 1) {
          num_rays = (int)d[1];
          dist_is_nhwc = false;
          out_h = (int)d[2];
          out_w = (int)d[3];
        }
      }
    }
  }

  float* prob_data = NULL;
  (void)ort->GetTensorMutableData(out_tensors[prob_idx], (void**)&prob_data);

  float* dist_data = NULL;
  (void)ort->GetTensorMutableData(out_tensors[dist_idx], (void**)&dist_data);

  struct StarCand {
    float cx, cy;
    float prob;
    float x1, y1, x2, y2;
    std::vector<float> vx;
    std::vector<float> vy;
  };
  std::vector<StarCand> candidates;
  size_t out_plane = (size_t)out_h * out_w;
  float grid_x = (float)in_w / (float)out_w;
  float grid_y = (float)in_h / (float)out_h;

  std::vector<float> cos_phi(num_rays);
  std::vector<float> sin_phi(num_rays);
  for (int k = 0; k < num_rays; ++k) {
    float phi = 2.0f * 3.14159265f * (float)k / (float)num_rays;
    cos_phi[k] = std::cos(phi);
    sin_phi[k] = std::sin(phi);
  }

  for (int y = 0; y < out_h; ++y) {
    for (int x = 0; x < out_w; ++x) {
      float p = prob_data[(size_t)y * out_w + x];
      if (p >= (float)prob_threshold) {
        StarCand cand;
        cand.cx = ((float)x + 0.5f) * grid_x;
        cand.cy = ((float)y + 0.5f) * grid_y;
        cand.prob = p;
        cand.vx.resize(num_rays);
        cand.vy.resize(num_rays);

        float min_x = 1e9f, min_y = 1e9f, max_x = -1e9f, max_y = -1e9f;
        for (int k = 0; k < num_rays; ++k) {
          float r = dist_is_nhwc ?
            dist_data[((size_t)y * out_w + x) * (size_t)num_rays + k] :
            dist_data[(size_t)k * out_plane + (size_t)y * out_w + x];
          float px = cand.cx + r * cos_phi[k];
          float py = cand.cy + r * sin_phi[k];
          cand.vx[k] = px;
          cand.vy[k] = py;
          if (px < min_x) min_x = px;
          if (py < min_y) min_y = py;
          if (px > max_x) max_x = px;
          if (py > max_y) max_y = py;
        }
        cand.x1 = min_x; cand.y1 = min_y; cand.x2 = max_x; cand.y2 = max_y;
        candidates.push_back(cand);
      }
    }
  }



  std::sort(candidates.begin(), candidates.end(), [](const StarCand& a, const StarCand& b) {
    return a.prob > b.prob;
  });

  std::vector<bool> suppressed(candidates.size(), false);
  std::vector<StarCand> kept;

  for (size_t i = 0; i < candidates.size(); ++i) {
    if (suppressed[i]) continue;
    kept.push_back(candidates[i]);

    float area_i = std::max(0.0f, candidates[i].x2 - candidates[i].x1) *
                   std::max(0.0f, candidates[i].y2 - candidates[i].y1);

    for (size_t j = i + 1; j < candidates.size(); ++j) {
      if (suppressed[j]) continue;

      float inter_x1 = std::max(candidates[i].x1, candidates[j].x1);
      float inter_y1 = std::max(candidates[i].y1, candidates[j].y1);
      float inter_x2 = std::min(candidates[i].x2, candidates[j].x2);
      float inter_y2 = std::min(candidates[i].y2, candidates[j].y2);

      float inter_w = std::max(0.0f, inter_x2 - inter_x1);
      float inter_h = std::max(0.0f, inter_y2 - inter_y1);
      float inter_area = inter_w * inter_h;

      float area_j = std::max(0.0f, candidates[j].x2 - candidates[j].x1) *
                     std::max(0.0f, candidates[j].y2 - candidates[j].y1);

      float union_area = area_i + area_j - inter_area;
      float iou = (union_area > 0.0f) ? (inter_area / union_area) : 0.0f;

      if (iou > (float)nms_threshold) {
        suppressed[j] = true;
      }
    }
  }

  double sx = orig_w / (double)in_w;
  double sy = orig_h / (double)in_h;
  int num_kept = (int)kept.size();

  Rcpp::NumericMatrix boxes(num_kept, 4);
  Rcpp::NumericVector scores(num_kept);
  Rcpp::NumericVector centers_x(num_kept);
  Rcpp::NumericVector centers_y(num_kept);
  Rcpp::List polys_x(num_kept);
  Rcpp::List polys_y(num_kept);

  for (int i = 0; i < num_kept; ++i) {
    boxes(i, 0) = std::max(0.0, std::min(orig_w, kept[i].x1 * sx));
    boxes(i, 1) = std::max(0.0, std::min(orig_h, kept[i].y1 * sy));
    boxes(i, 2) = std::max(0.0, std::min(orig_w, kept[i].x2 * sx));
    boxes(i, 3) = std::max(0.0, std::min(orig_h, kept[i].y2 * sy));
    scores[i] = kept[i].prob;
    centers_x[i] = kept[i].cx * sx;
    centers_y[i] = kept[i].cy * sy;

    Rcpp::NumericVector px_vec(num_rays);
    Rcpp::NumericVector py_vec(num_rays);
    for (int k = 0; k < num_rays; ++k) {
      px_vec[k] = kept[i].vx[k] * sx;
      py_vec[k] = kept[i].vy[k] * sy;
    }
    polys_x[i] = px_vec;
    polys_y[i] = py_vec;
  }

  int ow = (int)std::round(orig_w);
  int oh = (int)std::round(orig_h);
  Rcpp::IntegerMatrix labels(ow, oh);
  Rcpp::LogicalMatrix mask(ow, oh);

  for (int i = 0; i < num_kept; ++i) {
    int bx1 = std::max(0, (int)std::floor(boxes(i, 0)));
    int by1 = std::max(0, (int)std::floor(boxes(i, 1)));
    int bx2 = std::min(ow - 1, (int)std::ceil(boxes(i, 2)));
    int by2 = std::min(oh - 1, (int)std::ceil(boxes(i, 3)));

    Rcpp::NumericVector px_vec = polys_x[i];
    Rcpp::NumericVector py_vec = polys_y[i];

    for (int y = by1; y <= by2; ++y) {
      double py = (double)y;
      for (int x = bx1; x <= bx2; ++x) {
        double px = (double)x;
        bool inside = false;
        for (int j = 0, k = num_rays - 1; j < num_rays; k = j++) {
          if (((py_vec[j] > py) != (py_vec[k] > py)) &&
              (px < (px_vec[k] - px_vec[j]) * (py - py_vec[j]) / (py_vec[k] - py_vec[j]) + px_vec[j])) {
            inside = !inside;
          }
        }
        if (inside) {
          labels(x, y) = i + 1;
          mask(x, y) = true;
        }
      }
    }
  }

  for (size_t i = 0; i < num_outputs; ++i) ort->ReleaseValue(out_tensors[i]);
  ort->ReleaseValue(in_tensor);
  ort->ReleaseRunOptions(run_options);

  return Rcpp::List::create(
    Rcpp::Named("boxes") = boxes,
    Rcpp::Named("scores") = scores,
    Rcpp::Named("centers_x") = centers_x,
    Rcpp::Named("centers_y") = centers_y,
    Rcpp::Named("polygons_x") = polys_x,
    Rcpp::Named("polygons_y") = polys_y,
    Rcpp::Named("labels") = labels,
    Rcpp::Named("mask") = mask
  );
}

// [[Rcpp::export]]
Rcpp::NumericVector run_super_resolution_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    int scale = 4,
    int tile_size = 256,
    int tile_pad = 16,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int out_w = in_w * scale;
  int out_h = in_h * scale;
  size_t out_plane = (size_t)out_h * out_w;

  std::vector<float> full_out(3 * out_plane, 0.0f);
  std::vector<float> weight_map(out_plane, 0.0f);

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t in_plane = (size_t)in_h * in_w;
  const double* tensor_data = tensor_vec.begin();

  if (in_w <= tile_size && in_h <= tile_size) {
    int pad_w = (in_w % 8 == 0) ? in_w : (in_w + 8 - (in_w % 8));
    int pad_h = (in_h % 8 == 0) ? in_h : (in_h + 8 - (in_h % 8));
    size_t pad_plane = (size_t)pad_h * pad_w;
    size_t floats = 3 * pad_plane;
    std::vector<float> in_vals(floats);

    for (int c = 0; c < 3; ++c) {
      for (int py = 0; py < pad_h; ++py) {
        int src_y = std::min(py, in_h - 1);
        for (int px = 0; px < pad_w; ++px) {
          int src_x = std::min(px, in_w - 1);
          in_vals[(size_t)c * pad_plane + (size_t)py * pad_w + px] =
            (float)tensor_data[(size_t)c * in_plane + (size_t)src_y * in_w + src_x];
        }
      }
    }

    int64_t shape[4] = {1, 3, pad_h, pad_w};
    OrtValue* in_val = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, in_vals.data(), floats * sizeof(float),
      shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_val
    );

    OrtValue* out_val = NULL;
    OrtStatus* st = ort->Run(session, run_options, in_names.data(), (const OrtValue* const*)&in_val, 1, out_names.data(), 1, &out_val);
    if (st == NULL) {
      OrtTensorTypeAndShapeInfo* shape_info = NULL;
      (void)ort->GetTensorTypeAndShape(out_val, &shape_info);
      size_t num_dims = 0;
      (void)ort->GetDimensionsCount(shape_info, &num_dims);
      std::vector<int64_t> out_dims(num_dims);
      (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);
      ort->ReleaseTensorTypeAndShapeInfo(shape_info);

      int pad_out_h = (int)out_dims[num_dims - 2];
      int pad_out_w = (int)out_dims[num_dims - 1];
      int actual_scale = pad_out_h / pad_h;
      if (actual_scale <= 0) actual_scale = scale;

      if (actual_scale != scale) {
        scale = actual_scale;
        out_w = in_w * scale;
        out_h = in_h * scale;
        out_plane = (size_t)out_h * out_w;
        full_out.resize(3 * out_plane, 0.0f);
      }

      float* out_f = NULL;
      (void)ort->GetTensorMutableData(out_val, (void**)&out_f);
      size_t pad_out_plane = (size_t)pad_out_h * pad_out_w;

      for (int c = 0; c < 3; ++c) {
        for (int py = 0; py < out_h; ++py) {
          for (int px = 0; px < out_w; ++px) {
            float val = out_f[(size_t)c * pad_out_plane + (size_t)py * pad_out_w + px];
            full_out[(size_t)c * out_plane + (size_t)py * out_w + px] = std::max(0.0f, std::min(1.0f, val));
          }
        }
      }
      ort->ReleaseValue(out_val);
    } else {
      std::string msg = ort->GetErrorMessage(st);
      ort->ReleaseStatus(st);
      ort->ReleaseValue(in_val);
      ort->ReleaseRunOptions(run_options);
      Rcpp::stop("Super resolution run failed: " + msg);
    }
    ort->ReleaseValue(in_val);
  } else {
    int step = tile_size - 2 * tile_pad;
    if (step < 16) step = 16;
    bool scale_checked = false;

    for (int ty = 0; ty < in_h; ty += step) {
      for (int tx = 0; tx < in_w; tx += step) {
        R_CheckUserInterrupt();
        int x1 = std::max(0, tx - tile_pad);
        int y1 = std::max(0, ty - tile_pad);
        int x2 = std::min(in_w, tx + step + tile_pad);
        int y2 = std::min(in_h, ty + step + tile_pad);

        int cur_w = x2 - x1;
        int cur_h = y2 - y1;

        int pad_w = (cur_w % 8 == 0) ? cur_w : (cur_w + 8 - (cur_w % 8));
        int pad_h = (cur_h % 8 == 0) ? cur_h : (cur_h + 8 - (cur_h % 8));
        size_t cur_pad_plane = (size_t)pad_w * pad_h;
        size_t cur_floats = 3 * cur_pad_plane;
        std::vector<float> cur_in(cur_floats);

        for (int c = 0; c < 3; ++c) {
          for (int py = 0; py < pad_h; ++py) {
            int src_y = y1 + std::min(py, cur_h - 1);
            for (int px = 0; px < pad_w; ++px) {
              int src_x = x1 + std::min(px, cur_w - 1);
              cur_in[(size_t)c * cur_pad_plane + (size_t)py * pad_w + px] =
                (float)tensor_data[(size_t)c * in_plane + (size_t)src_y * in_w + src_x];
            }
          }
        }

        int64_t cur_shape[4] = {1, 3, pad_h, pad_w};
        OrtValue* in_val = NULL;
        (void)ort->CreateTensorWithDataAsOrtValue(
          memory_info, cur_in.data(), cur_floats * sizeof(float),
          cur_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_val
        );

        OrtValue* out_val = NULL;
        OrtStatus* st = ort->Run(session, run_options, in_names.data(), (const OrtValue* const*)&in_val, 1, out_names.data(), 1, &out_val);
        if (st == NULL) {
          OrtTensorTypeAndShapeInfo* shape_info = NULL;
          (void)ort->GetTensorTypeAndShape(out_val, &shape_info);
          size_t num_dims = 0;
          (void)ort->GetDimensionsCount(shape_info, &num_dims);
          std::vector<int64_t> out_dims(num_dims);
          (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);
          ort->ReleaseTensorTypeAndShapeInfo(shape_info);

          int pad_out_h = (int)out_dims[num_dims - 2];
          int pad_out_w = (int)out_dims[num_dims - 1];
          int actual_scale = pad_out_h / pad_h;
          if (actual_scale <= 0) actual_scale = scale;

          if (!scale_checked) {
            scale_checked = true;
            if (actual_scale != scale) {
              scale = actual_scale;
              out_w = in_w * scale;
              out_h = in_h * scale;
              out_plane = (size_t)out_h * out_w;
              full_out.assign(3 * out_plane, 0.0f);
              weight_map.assign(out_plane, 0.0f);
            }
          }

          float* out_f = NULL;
          (void)ort->GetTensorMutableData(out_val, (void**)&out_f);

          int cur_out_w = cur_w * scale;
          int cur_out_h = cur_h * scale;
          size_t cur_pad_out_plane = (size_t)pad_out_w * pad_out_h;

          int dst_x1 = x1 * scale;
          int dst_y1 = y1 * scale;

          for (int py = 0; py < cur_out_h; ++py) {
            int gy = dst_y1 + py;
            if (gy >= out_h) continue;

            float wy = 1.0f;
            if (py < tile_pad * scale && dst_y1 > 0) wy = (float)py / (float)(tile_pad * scale);
            else if (py > cur_out_h - tile_pad * scale && dst_y1 + cur_out_h < out_h)
              wy = (float)(cur_out_h - py) / (float)(tile_pad * scale);

            for (int px = 0; px < cur_out_w; ++px) {
              int gx = dst_x1 + px;
              if (gx >= out_w) continue;

              float wx = 1.0f;
              if (px < tile_pad * scale && dst_x1 > 0) wx = (float)px / (float)(tile_pad * scale);
              else if (px > cur_out_w - tile_pad * scale && dst_x1 + cur_out_w < out_w)
                wx = (float)(cur_out_w - px) / (float)(tile_pad * scale);

              float w = wx * wy;
              if (w <= 0.0f) w = 1e-4f;

              size_t dst_idx = (size_t)gy * out_w + gx;
              size_t src_idx = (size_t)py * pad_out_w + px;

              weight_map[dst_idx] += w;
              for (int c = 0; c < 3; ++c) {
                full_out[(size_t)c * out_plane + dst_idx] += w * out_f[(size_t)c * cur_pad_out_plane + src_idx];
              }
            }
          }
          ort->ReleaseValue(out_val);
        } else {
          std::string msg = ort->GetErrorMessage(st);
          ort->ReleaseStatus(st);
          ort->ReleaseValue(in_val);
          ort->ReleaseRunOptions(run_options);
          Rcpp::stop("Super resolution tile run failed: " + msg);
        }
        ort->ReleaseValue(in_val);
      }
    }

    for (size_t i = 0; i < out_plane; ++i) {
      float total_w = weight_map[i];
      if (total_w > 0.0f) {
        for (int c = 0; c < 3; ++c) {
          full_out[(size_t)c * out_plane + i] /= total_w;
          full_out[(size_t)c * out_plane + i] = std::max(0.0f, std::min(1.0f, full_out[(size_t)c * out_plane + i]));
        }
      }
    }
  }

  ort->ReleaseRunOptions(run_options);

  Rcpp::NumericVector res(3 * out_plane);
  for (size_t i = 0; i < 3 * out_plane; ++i) res[i] = (double)full_out[i];
  return res;
}

// [[Rcpp::export]]
Rcpp::NumericVector run_dual_image_inference_cpp(
    Rcpp::NumericVector img1_vec,
    Rcpp::NumericVector img2_vec,
    int in_w,
    int in_h,
    std::string model_path = "",
    std::string lib_path = "",
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  if (in_names.size() < 2) {
    Rcpp::stop("The ONNX model must accept at least 2 input tensors (e.g. img1, img2).");
  }
  if (out_names.empty()) {
    Rcpp::stop("The ONNX model does not have any output tensor.");
  }

  size_t total_floats = (size_t)(3 * in_h * in_w);
  if ((size_t)img1_vec.size() < total_floats || (size_t)img2_vec.size() < total_floats) {
    Rcpp::stop("Input tensor vectors size does not match 3 * in_h * in_w.");
  }

  int64_t in_shape[4] = {1, 3, (int64_t)in_h, (int64_t)in_w};

  std::vector<float> in_vals1(total_floats);
  std::vector<float> in_vals2(total_floats);
  const double* p1 = img1_vec.begin();
  const double* p2 = img2_vec.begin();

  #pragma omp parallel for schedule(static) if(total_floats > 20000)
  for (size_t i = 0; i < total_floats; ++i) {
    in_vals1[i] = (float)p1[i];
    in_vals2[i] = (float)p2[i];
  }

  OrtValue* in_val1 = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals1.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_val1
  );

  OrtValue* in_val2 = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals2.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_val2
  );

  const char* run_in_names[] = { in_names[0], in_names[1] };
  const OrtValue* run_in_tensors[] = { in_val1, in_val2 };
  const char* run_out_names[] = { out_names[0] };
  OrtValue* out_val = NULL;

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtStatus* status = ort->Run(
    session,
    run_options,
    run_in_names,
    run_in_tensors,
    2,
    run_out_names,
    1,
    &out_val
  );
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(in_val1);
  ort->ReleaseValue(in_val2);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    Rcpp::stop("Dual-image ONNX Run failed: " + msg);
  }

  float* out_f = NULL;
  (void)ort->GetTensorMutableData(out_val, (void**)&out_f);

  Rcpp::NumericVector res(total_floats);
  double* res_ptr = res.begin();

  #pragma omp parallel for schedule(static) if(total_floats > 20000)
  for (size_t i = 0; i < total_floats; ++i) {
    float v = out_f[i];
    if (v < 0.0f) v = 0.0f;
    if (v > 1.0f) v = 1.0f;
    res_ptr[i] = (double)v;
  }

  ort->ReleaseValue(out_val);
  return res;
}

// [[Rcpp::export]]
Rcpp::NumericVector preprocess_yolo_cpp(
    SEXP img_data,
    int target_size = 640
) {
  SEXP dim_attr = Rf_getAttrib(img_data, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 2) {
    Rcpp::stop("img_data must be a 2D or 3D array/matrix");
  }

  int num_dims = Rf_length(dim_attr);
  int* dims_ptr = INTEGER(dim_attr);
  int orig_w = 0, orig_h = 0, nch = 1;
  bool is_ch_first = false;

  if (num_dims == 2) {
    orig_w = dims_ptr[0];
    orig_h = dims_ptr[1];
    nch = 1;
  } else {
    if (dims_ptr[0] == 3) {
      // Channel-first: [3, W, H] (raw bitmap buffer)
      is_ch_first = true;
      nch = 3;
      orig_w = dims_ptr[1];
      orig_h = dims_ptr[2];
    } else {
      // Channel-last: [W, H, 3] (standard pliman Image)
      is_ch_first = false;
      orig_w = dims_ptr[0];
      orig_h = dims_ptr[1];
      nch = dims_ptr[2];
    }
  }

  bool is_raw_data = (TYPEOF(img_data) == RAWSXP);
  const Rbyte* raw_ptr = is_raw_data ? RAW(img_data) : NULL;
  const double* dbl_ptr = !is_raw_data ? REAL(img_data) : NULL;

  float val_scale = 1.0f;
  if (is_raw_data) {
    val_scale = 1.0f / 255.0f;
  } else {
    // Check if values exceed 1.5
    size_t check_len = std::min((size_t)1000, (size_t)Rf_length(img_data));
    double max_sample = 0.0;
    for (size_t i = 0; i < check_len; ++i) {
      if (dbl_ptr[i] > max_sample) max_sample = dbl_ptr[i];
    }
    if (max_sample > 1.5) val_scale = 1.0f / 255.0f;
  }

  float gain = std::min((float)target_size / (float)orig_w, (float)target_size / (float)orig_h);
  int new_w = std::max(1, (int)std::round(orig_w * gain));
  int new_h = std::max(1, (int)std::round(orig_h * gain));
  float pad_x = ((float)target_size - (float)new_w) / 2.0f;
  float pad_y = ((float)target_size - (float)new_h) / 2.0f;
  int x1 = (int)std::floor(pad_x);
  int y1 = (int)std::floor(pad_y);

  size_t plane_size = (size_t)target_size * target_size;
  size_t total_floats = 3 * plane_size;
  Rcpp::NumericVector out_tensor(total_floats);
  double fill_val = 114.0 / 255.0;
  std::fill(out_tensor.begin(), out_tensor.end(), fill_val);
  double* out_ptr = REAL(out_tensor);

  struct HorizWeight {
    int x0;
    int x1_idx;
    float dx0;
    float dx1;
  };
  std::vector<HorizWeight> hw(new_w);
  for (int x = 0; x < new_w; ++x) {
    float src_x = ((float)x + 0.5f) / gain - 0.5f;
    if (src_x < 0.0f) src_x = 0.0f;
    if (src_x > (float)(orig_w - 1)) src_x = (float)(orig_w - 1);
    int x0 = (int)std::floor(src_x);
    int x1_idx = std::min(x0 + 1, orig_w - 1);
    float dx = src_x - (float)x0;
    hw[x].x0 = x0;
    hw[x].x1_idx = x1_idx;
    hw[x].dx0 = 1.0f - dx;
    hw[x].dx1 = dx;
  }

  if (is_raw_data && is_ch_first) {
    // Fast path: Webcam / raw buffer [3, orig_w, orig_h]
    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(orig_h - 1)) src_y = (float)(orig_h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, orig_h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;

      size_t row_stride = (size_t)3 * orig_w;
      const Rbyte* row0 = raw_ptr + (size_t)y0 * row_stride;
      const Rbyte* row1 = raw_ptr + (size_t)y1_idx * row_stride;

      for (int x = 0; x < new_w; ++x) {
        const auto& w = hw[x];
        float w00 = w.dx0 * dy0;
        float w10 = w.dx1 * dy0;
        float w01 = w.dx0 * dy1;
        float w11 = w.dx1 * dy1;

        size_t off00 = (size_t)w.x0 * 3;
        size_t off10 = (size_t)w.x1_idx * 3;

        size_t dst_idx = dst_base + x;

        for (int c = 0; c < 3; ++c) {
          float p00 = (float)row0[off00 + c];
          float p10 = (float)row0[off10 + c];
          float p01 = (float)row1[off00 + c];
          float p11 = (float)row1[off10 + c];
          float val = (w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11) * val_scale;
          out_ptr[(size_t)c * plane_size + dst_idx] = (double)val;
        }
      }
    }
  } else if (is_raw_data && !is_ch_first) {
    // Fast path: Raw [orig_w, orig_h, nch]
    size_t plane_src = (size_t)orig_w * orig_h;
    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(orig_h - 1)) src_y = (float)(orig_h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, orig_h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;

      for (int x = 0; x < new_w; ++x) {
        const auto& w = hw[x];
        float w00 = w.dx0 * dy0;
        float w10 = w.dx1 * dy0;
        float w01 = w.dx0 * dy1;
        float w11 = w.dx1 * dy1;

        size_t idx00 = (size_t)w.x0 + (size_t)y0 * orig_w;
        size_t idx10 = (size_t)w.x1_idx + (size_t)y0 * orig_w;
        size_t idx01 = (size_t)w.x0 + (size_t)y1_idx * orig_w;
        size_t idx11 = (size_t)w.x1_idx + (size_t)y1_idx * orig_w;

        size_t dst_idx = dst_base + x;

        for (int c = 0; c < 3; ++c) {
          size_t c_off = (size_t)std::min(c, nch - 1) * plane_src;
          float p00 = (float)raw_ptr[idx00 + c_off];
          float p10 = (float)raw_ptr[idx10 + c_off];
          float p01 = (float)raw_ptr[idx01 + c_off];
          float p11 = (float)raw_ptr[idx11 + c_off];
          float val = (w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11) * val_scale;
          out_ptr[(size_t)c * plane_size + dst_idx] = (double)val;
        }
      }
    }
  } else {
    // General path (standard pliman Image doubles)
    size_t plane_src = (size_t)orig_w * orig_h;
    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(orig_h - 1)) src_y = (float)(orig_h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, orig_h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;

      for (int x = 0; x < new_w; ++x) {
        const auto& w = hw[x];
        float w00 = w.dx0 * dy0;
        float w10 = w.dx1 * dy0;
        float w01 = w.dx0 * dy1;
        float w11 = w.dx1 * dy1;

        size_t idx00 = (size_t)w.x0 + (size_t)y0 * orig_w;
        size_t idx10 = (size_t)w.x1_idx + (size_t)y0 * orig_w;
        size_t idx01 = (size_t)w.x0 + (size_t)y1_idx * orig_w;
        size_t idx11 = (size_t)w.x1_idx + (size_t)y1_idx * orig_w;

        size_t dst_idx = dst_base + x;

        for (int c = 0; c < 3; ++c) {
          size_t c_off = (size_t)std::min(c, nch - 1) * plane_src;
          float p00 = (float)dbl_ptr[idx00 + c_off];
          float p10 = (float)dbl_ptr[idx10 + c_off];
          float p01 = (float)dbl_ptr[idx01 + c_off];
          float p11 = (float)dbl_ptr[idx11 + c_off];
          float val = (w00 * p00 + w10 * p10 + w01 * p01 + w11 * p11) * val_scale;
          out_ptr[(size_t)c * plane_size + dst_idx] = (double)val;
        }
      }
    }
  }

  out_tensor.attr("gain") = gain;
  out_tensor.attr("pad_x") = pad_x;
  out_tensor.attr("pad_y") = pad_y;
  out_tensor.attr("orig_w") = orig_w;
  out_tensor.attr("orig_h") = orig_h;
  out_tensor.attr("target_size") = target_size;

  return out_tensor;
}

#include <fstream>

// ==============================================================================
// 3D POINT CLOUD BACK-PROJECTION & SURFACE NORMALS
// ==============================================================================

// [[Rcpp::export]]
Rcpp::DataFrame generate_pointcloud_cpp(
    Rcpp::NumericMatrix depth_mat,
    Rcpp::NumericMatrix r_mat,
    Rcpp::NumericMatrix g_mat,
    Rcpp::NumericMatrix b_mat,
    Rcpp::Nullable<Rcpp::NumericMatrix> mask_mat = R_NilValue,
    double fov_deg = 60.0,
    int subsample = 1,
    bool invert_depth = true,
    double z_min = 0.0,
    double z_max = 1000.0,
    bool estimate_normals = true
) {
  int w = depth_mat.nrow();
  int h = depth_mat.ncol();
  bool has_mask = mask_mat.isNotNull();
  Rcpp::NumericMatrix mask;
  if (has_mask) {
    mask = Rcpp::as<Rcpp::NumericMatrix>(mask_mat);
  }

  int step = std::max(1, subsample);
  double cx = (double)w / 2.0;
  double cy = (double)h / 2.0;
  #ifndef M_PI
  #define M_PI 3.14159265358979323846
  #endif
  double fov_rad = fov_deg * M_PI / 180.0;
  double f = ((double)std::max(w, h) / 2.0) / std::tan(fov_rad / 2.0);

  std::vector<double> out_x, out_y, out_z, out_r, out_g, out_b;
  std::vector<double> out_nx, out_ny, out_nz, out_angle;
  std::vector<int> out_u, out_v;

  size_t est_pts = (size_t)(w / step) * (size_t)(h / step);
  out_x.reserve(est_pts);
  out_y.reserve(est_pts);
  out_z.reserve(est_pts);
  out_r.reserve(est_pts);
  out_g.reserve(est_pts);
  out_b.reserve(est_pts);
  if (estimate_normals) {
    out_nx.reserve(est_pts);
    out_ny.reserve(est_pts);
    out_nz.reserve(est_pts);
    out_angle.reserve(est_pts);
  }
  out_u.reserve(est_pts);
  out_v.reserve(est_pts);

  for (int y = 0; y < h; y += step) {
    for (int x = 0; x < w; x += step) {
      if (has_mask && mask(x, y) <= 0.5) {
        continue;
      }
      double d = depth_mat(x, y);
      if (std::isnan(d) || std::isinf(d)) continue;

      double Z = invert_depth ? (1.0 / std::max(d, 1e-4)) : d;
      if (Z < z_min || Z > z_max) continue;

      double X = ((double)x + 0.5 - cx) * Z / f;
      double Y = ((double)y + 0.5 - cy) * Z / f;

      double R_val = std::max(0.0, std::min(1.0, (double)r_mat(x, y)));
      double G_val = std::max(0.0, std::min(1.0, (double)g_mat(x, y)));
      double B_val = std::max(0.0, std::min(1.0, (double)b_mat(x, y)));

      out_x.push_back(X);
      out_y.push_back(Y);
      out_z.push_back(Z);
      out_r.push_back(R_val);
      out_g.push_back(G_val);
      out_b.push_back(B_val);
      out_u.push_back(x + 1);
      out_v.push_back(y + 1);

      if (estimate_normals) {
        int xl = std::max(0, x - 1);
        int xr = std::min(w - 1, x + 1);
        int yu = std::max(0, y - 1);
        int yd = std::min(h - 1, y + 1);

        double dl = depth_mat(xl, y);
        double dr = depth_mat(xr, y);
        double du = depth_mat(x, yu);
        double dd = depth_mat(x, yd);

        double zl = invert_depth ? (1.0 / std::max(dl, 1e-4)) : dl;
        double zr = invert_depth ? (1.0 / std::max(dr, 1e-4)) : dr;
        double zu = invert_depth ? (1.0 / std::max(du, 1e-4)) : du;
        double zd = invert_depth ? (1.0 / std::max(dd, 1e-4)) : dd;

        double Xr = ((double)xr + 0.5 - cx) * zr / f;
        double Yr = ((double)y  + 0.5 - cy) * zr / f;
        double Xl = ((double)xl + 0.5 - cx) * zl / f;
        double Yl = ((double)y  + 0.5 - cy) * zl / f;
        double Tux = Xr - Xl;
        double Tuy = Yr - Yl;
        double Tuz = zr - zl;

        double Xd = ((double)x + 0.5 - cx) * zd / f;
        double Yd = ((double)yd + 0.5 - cy) * zd / f;
        double Xu = ((double)x + 0.5 - cx) * zu / f;
        double Yu = ((double)yu + 0.5 - cy) * zu / f;
        double Tvx = Xd - Xu;
        double Tvy = Yd - Yu;
        double Tvz = zd - zu;

        double Nx = Tuy * Tvz - Tuz * Tvy;
        double Ny = Tuz * Tvx - Tux * Tvz;
        double Nz = Tux * Tvy - Tuy * Tvx;
        double L = std::sqrt(Nx * Nx + Ny * Ny + Nz * Nz);

        double nx = 0.0, ny = 0.0, nz = -1.0;
        double angle = 0.0;
        if (L > 1e-7) {
          nx = Nx / L;
          ny = Ny / L;
          nz = Nz / L;
          if (nz > 0.0) {
            nx = -nx;
            ny = -ny;
            nz = -nz;
          }
          double cos_val = std::abs(nz);
          if (cos_val > 1.0) cos_val = 1.0;
          angle = std::acos(cos_val) * 180.0 / M_PI;
        }
        out_nx.push_back(nx);
        out_ny.push_back(ny);
        out_nz.push_back(nz);
        out_angle.push_back(angle);
      }
    }
  }

  if (estimate_normals) {
    return Rcpp::DataFrame::create(
      Rcpp::Named("x") = out_x,
      Rcpp::Named("y") = out_y,
      Rcpp::Named("z") = out_z,
      Rcpp::Named("r") = out_r,
      Rcpp::Named("g") = out_g,
      Rcpp::Named("b") = out_b,
      Rcpp::Named("nx") = out_nx,
      Rcpp::Named("ny") = out_ny,
      Rcpp::Named("nz") = out_nz,
      Rcpp::Named("angle") = out_angle,
      Rcpp::Named("u") = out_u,
      Rcpp::Named("v") = out_v,
      Rcpp::Named("stringsAsFactors") = false
    );
  } else {
    return Rcpp::DataFrame::create(
      Rcpp::Named("x") = out_x,
      Rcpp::Named("y") = out_y,
      Rcpp::Named("z") = out_z,
      Rcpp::Named("r") = out_r,
      Rcpp::Named("g") = out_g,
      Rcpp::Named("b") = out_b,
      Rcpp::Named("u") = out_u,
      Rcpp::Named("v") = out_v,
      Rcpp::Named("stringsAsFactors") = false
    );
  }
}

// [[Rcpp::export]]
bool export_ply_cpp(
    std::string file_path,
    Rcpp::NumericVector x,
    Rcpp::NumericVector y,
    Rcpp::NumericVector z,
    Rcpp::NumericVector r,
    Rcpp::NumericVector g,
    Rcpp::NumericVector b,
    Rcpp::Nullable<Rcpp::NumericVector> nx = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> ny = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> nz = R_NilValue,
    bool binary = true
) {
  size_t n = (size_t)x.size();
  bool has_normals = nx.isNotNull() && ny.isNotNull() && nz.isNotNull();
  Rcpp::NumericVector n_x, n_y, n_z;
  if (has_normals) {
    n_x = Rcpp::as<Rcpp::NumericVector>(nx);
    n_y = Rcpp::as<Rcpp::NumericVector>(ny);
    n_z = Rcpp::as<Rcpp::NumericVector>(nz);
  }

  std::ofstream out;
  if (binary) {
    out.open(file_path.c_str(), std::ios::out | std::ios::binary);
  } else {
    out.open(file_path.c_str(), std::ios::out);
  }
  if (!out.is_open()) return false;

  out << "ply\n";
  if (binary) {
    out << "format binary_little_endian 1.0\n";
  } else {
    out << "format ascii 1.0\n";
  }
  out << "comment Exported by pliman (Plant Image Analysis)\n";
  out << "element vertex " << n << "\n";
  out << "property float x\n";
  out << "property float y\n";
  out << "property float z\n";
  out << "property uchar red\n";
  out << "property uchar green\n";
  out << "property uchar blue\n";
  if (has_normals) {
    out << "property float nx\n";
    out << "property float ny\n";
    out << "property float nz\n";
  }
  out << "end_header\n";

  if (binary) {
    for (size_t i = 0; i < n; ++i) {
      float px = (float)x[i];
      float py = (float)y[i];
      float pz = (float)z[i];
      uint8_t cr = (uint8_t)std::max(0, std::min(255, (int)std::round(r[i] * 255.0)));
      uint8_t cg = (uint8_t)std::max(0, std::min(255, (int)std::round(g[i] * 255.0)));
      uint8_t cb = (uint8_t)std::max(0, std::min(255, (int)std::round(b[i] * 255.0)));
      out.write(reinterpret_cast<const char*>(&px), sizeof(float));
      out.write(reinterpret_cast<const char*>(&py), sizeof(float));
      out.write(reinterpret_cast<const char*>(&pz), sizeof(float));
      out.write(reinterpret_cast<const char*>(&cr), sizeof(uint8_t));
      out.write(reinterpret_cast<const char*>(&cg), sizeof(uint8_t));
      out.write(reinterpret_cast<const char*>(&cb), sizeof(uint8_t));
      if (has_normals) {
        float pnx = (float)n_x[i];
        float pny = (float)n_y[i];
        float pnz = (float)n_z[i];
        out.write(reinterpret_cast<const char*>(&pnx), sizeof(float));
        out.write(reinterpret_cast<const char*>(&pny), sizeof(float));
        out.write(reinterpret_cast<const char*>(&pnz), sizeof(float));
      }
    }
  } else {
    for (size_t i = 0; i < n; ++i) {
      int cr = std::max(0, std::min(255, (int)std::round(r[i] * 255.0)));
      int cg = std::max(0, std::min(255, (int)std::round(g[i] * 255.0)));
      int cb = std::max(0, std::min(255, (int)std::round(b[i] * 255.0)));
      out << x[i] << " " << y[i] << " " << z[i] << " "
          << cr << " " << cg << " " << cb;
      if (has_normals) {
        out << " " << n_x[i] << " " << n_y[i] << " " << n_z[i];
      }
      out << "\n";
    }
  }
  out.close();
  return true;
}

// ==============================================================================
// IMAGE RESTORATION (ZERO-DCE, NAFNET, RESTORMER)
// ==============================================================================

// [[Rcpp::export]]
Rcpp::NumericVector run_image_restore_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1,
    int tile_size = 0,
    int tile_pad = 16
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  size_t plane = (size_t)in_w * in_h;
  size_t total_floats = 3 * plane;

  if (tile_size <= 0 || (in_w <= tile_size && in_h <= tile_size)) {
    int pad_w = (in_w % 32 == 0) ? in_w : (((in_w / 32) + 1) * 32);
    int pad_h = (in_h % 32 == 0) ? in_h : (((in_h / 32) + 1) * 32);
    size_t pad_plane = (size_t)pad_w * pad_h;
    size_t pad_floats = 3 * pad_plane;

    std::vector<float> in_vals(pad_floats, 0.0f);
    for (int c = 0; c < 3; ++c) {
      size_t c_src = (size_t)c * plane;
      size_t c_dst = (size_t)c * pad_plane;
      for (int y = 0; y < in_h; ++y) {
        for (int x = 0; x < in_w; ++x) {
          in_vals[c_dst + (size_t)y * pad_w + x] = (float)tensor_vec[c_src + (size_t)y * in_w + x];
        }
        for (int x = in_w; x < pad_w; ++x) {
          in_vals[c_dst + (size_t)y * pad_w + x] = (float)tensor_vec[c_src + (size_t)y * in_w + (in_w - 1)];
        }
      }
      for (int y = in_h; y < pad_h; ++y) {
        for (int x = 0; x < pad_w; ++x) {
          in_vals[c_dst + (size_t)y * pad_w + x] = in_vals[c_dst + (size_t)(in_h - 1) * pad_w + x];
        }
      }
    }

    int64_t in_shape[4] = {1, 3, pad_h, pad_w};
    OrtValue* in_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, in_vals.data(), pad_floats * sizeof(float),
      in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
    );

    OrtRunOptions* run_options = NULL;
    (void)ort->CreateRunOptions(&run_options);
    (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

    OrtValue* out_tensor = NULL;
    OrtStatus* status = ort->Run(
      session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
      1, out_names.data(), 1, &out_tensor
    );
    ort->ReleaseRunOptions(run_options);
    ort->ReleaseValue(in_tensor);

    if (status != NULL) {
      std::string msg = ort->GetErrorMessage(status);
      ort->ReleaseStatus(status);
      Rcpp::stop("Image restoration inference failed: " + msg);
    }

    float* out_data = NULL;
    (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

    Rcpp::NumericVector result(total_floats);
    for (int c = 0; c < 3; ++c) {
      size_t c_src = (size_t)c * pad_plane;
      size_t c_dst = (size_t)c * plane;
      for (int y = 0; y < in_h; ++y) {
        for (int x = 0; x < in_w; ++x) {
          float v = out_data[c_src + (size_t)y * pad_w + x];
          if (v < 0.0f) v = 0.0f;
          if (v > 1.0f) v = 1.0f;
          result[c_dst + (size_t)y * in_w + x] = (double)v;
        }
      }
    }
    ort->ReleaseValue(out_tensor);
    return result;
  }

  int step = tile_size - 2 * tile_pad;
  if (step < 16) step = 16;
  std::vector<float> full_out(total_floats, 0.0f);
  std::vector<float> weight_map(plane, 0.0f);

  for (int y = 0; y < in_h; y += step) {
    for (int x = 0; x < in_w; x += step) {
      int x1 = std::max(0, x - tile_pad);
      int y1 = std::max(0, y - tile_pad);
      int x2 = std::min(in_w, x + step + tile_pad);
      int y2 = std::min(in_h, y + step + tile_pad);
      int tw = x2 - x1;
      int th = y2 - y1;

      int pad_tw = (tw % 32 == 0) ? tw : (((tw / 32) + 1) * 32);
      int pad_th = (th % 32 == 0) ? th : (((th / 32) + 1) * 32);
      size_t pad_tile_plane = (size_t)pad_tw * pad_th;

      std::vector<float> tile_in(3 * pad_tile_plane, 0.0f);
      for (int c = 0; c < 3; ++c) {
        size_t c_src = (size_t)c * plane;
        size_t c_dst = (size_t)c * pad_tile_plane;
        for (int ty = 0; ty < th; ++ty) {
          for (int tx = 0; tx < tw; ++tx) {
            tile_in[c_dst + (size_t)ty * pad_tw + tx] = (float)tensor_vec[c_src + (size_t)(y1 + ty) * in_w + (x1 + tx)];
          }
          for (int tx = tw; tx < pad_tw; ++tx) {
            tile_in[c_dst + (size_t)ty * pad_tw + tx] = (float)tensor_vec[c_src + (size_t)(y1 + ty) * in_w + (x1 + tw - 1)];
          }
        }
        for (int ty = th; ty < pad_th; ++ty) {
          for (int tx = 0; tx < pad_tw; ++tx) {
            tile_in[c_dst + (size_t)ty * pad_tw + tx] = tile_in[c_dst + (size_t)(th - 1) * pad_tw + tx];
          }
        }
      }

      int64_t tile_shape[4] = {1, 3, pad_th, pad_tw};
      OrtValue* in_tensor = NULL;
      (void)ort->CreateTensorWithDataAsOrtValue(
        memory_info, tile_in.data(), 3 * pad_tile_plane * sizeof(float),
        tile_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
      );

      OrtRunOptions* run_options = NULL;
      (void)ort->CreateRunOptions(&run_options);
      (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

      OrtValue* out_tensor = NULL;
      OrtStatus* status = ort->Run(
        session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
        1, out_names.data(), 1, &out_tensor
      );
      ort->ReleaseRunOptions(run_options);
      ort->ReleaseValue(in_tensor);

      if (status != NULL) {
        ort->ReleaseStatus(status);
        continue;
      }

      float* out_data = NULL;
      (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

      for (int ty = 0; ty < th; ++ty) {
        float wy = 1.0f;
        if (tile_pad > 0) {
          if (ty < tile_pad && y1 > 0) wy = (float)ty / (float)tile_pad;
          if (ty >= th - tile_pad && y2 < in_h) wy = (float)(th - 1 - ty) / (float)tile_pad;
        }
        for (int tx = 0; tx < tw; ++tx) {
          float wx = 1.0f;
          if (tile_pad > 0) {
            if (tx < tile_pad && x1 > 0) wx = (float)tx / (float)tile_pad;
            if (tx >= tw - tile_pad && x2 < in_w) wx = (float)(tw - 1 - tx) / (float)tile_pad;
          }
          float w = wx * wy;
          if (w <= 0.0f) w = 1e-4f;

          int gy = y1 + ty;
          int gx = x1 + tx;
          size_t g_idx = (size_t)gy * in_w + gx;
          size_t t_idx = (size_t)ty * pad_tw + tx;

          weight_map[g_idx] += w;
          for (int c = 0; c < 3; ++c) {
            full_out[(size_t)c * plane + g_idx] += w * out_data[(size_t)c * pad_tile_plane + t_idx];
          }
        }
      }
      ort->ReleaseValue(out_tensor);
    }
  }

  Rcpp::NumericVector result(total_floats);
  for (size_t i = 0; i < plane; ++i) {
    float inv_w = (weight_map[i] > 1e-6f) ? (1.0f / weight_map[i]) : 1.0f;
    for (int c = 0; c < 3; ++c) {
      size_t idx = (size_t)c * plane + i;
      float v = full_out[idx] * inv_w;
      if (v < 0.0f) v = 0.0f;
      if (v > 1.0f) v = 1.0f;
      result[idx] = (double)v;
    }
  }
  return result;
}

// ==============================================================================
// DENSITY ESTIMATION & COUNTING (CSRNET / DM-COUNT)
// ==============================================================================

// [[Rcpp::export]]
Rcpp::NumericMatrix run_density_map_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int pad_w = (in_w % 8 == 0) ? in_w : (((in_w / 8) + 1) * 8);
  int pad_h = (in_h % 8 == 0) ? in_h : (((in_h / 8) + 1) * 8);
  size_t pad_plane = (size_t)pad_w * pad_h;
  size_t total_floats = 3 * pad_plane;
  size_t plane_src = (size_t)in_w * in_h;

  std::vector<float> in_vals(total_floats, 0.0f);
  for (int c = 0; c < 3; ++c) {
    size_t c_src = (size_t)c * plane_src;
    size_t c_dst = (size_t)c * pad_plane;
    for (int y = 0; y < in_h; ++y) {
      for (int x = 0; x < in_w; ++x) {
        in_vals[c_dst + (size_t)y * pad_w + x] = (float)tensor_vec[c_src + (size_t)y * in_w + x];
      }
    }
  }

  int64_t in_shape[4] = {1, 3, pad_h, pad_w};
  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(in_tensor);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    Rcpp::stop("Density map inference failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensor, &shape_info);
  size_t num_dims = 0;
  (void)ort->GetDimensionsCount(shape_info, &num_dims);
  std::vector<int64_t> out_dims(num_dims);
  (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);

  int out_h = (int)out_dims[num_dims - 2];
  int out_w = (int)out_dims[num_dims - 1];

  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  Rcpp::NumericMatrix density(out_w, out_h);
  for (int y = 0; y < out_h; ++y) {
    for (int x = 0; x < out_w; ++x) {
      float v = out_data[(size_t)y * out_w + x];
      density(x, y) = (double)(v > 0.0f ? v : 0.0f);
    }
  }

  ort->ReleaseValue(out_tensor);
  return density;
}

// ==============================================================================
// FIELD OCR (DBNET TEXT DETECTOR & CRNN/SVTR RECOGNIZER)
// ==============================================================================

// [[Rcpp::export]]
Rcpp::NumericMatrix run_ocr_det_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int pad_w = (in_w % 32 == 0) ? in_w : (((in_w / 32) + 1) * 32);
  int pad_h = (in_h % 32 == 0) ? in_h : (((in_h / 32) + 1) * 32);
  size_t pad_plane = (size_t)pad_w * pad_h;
  size_t total_floats = 3 * pad_plane;
  size_t plane_src = (size_t)in_w * in_h;

  std::vector<float> in_vals(total_floats, 0.0f);
  for (int c = 0; c < 3; ++c) {
    size_t c_src = (size_t)c * plane_src;
    size_t c_dst = (size_t)c * pad_plane;
    for (int y = 0; y < in_h; ++y) {
      for (int x = 0; x < in_w; ++x) {
        in_vals[c_dst + (size_t)y * pad_w + x] = (float)tensor_vec[c_src + (size_t)y * in_w + x];
      }
    }
  }

  int64_t in_shape[4] = {1, 3, pad_h, pad_w};
  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(in_tensor);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    Rcpp::stop("OCR text detection inference failed: " + msg);
  }

  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  Rcpp::NumericMatrix prob_map(in_w, in_h);
  for (int y = 0; y < in_h; ++y) {
    for (int x = 0; x < in_w; ++x) {
      float v = out_data[(size_t)y * pad_w + x];
      prob_map(x, y) = (double)v;
    }
  }

  ort->ReleaseValue(out_tensor);
  return prob_map;
}

// [[Rcpp::export]]
Rcpp::List run_craft_det_cpp(
    Rcpp::NumericVector tensor_vec,
    int in_w,
    int in_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  int pad_w = (in_w % 32 == 0) ? in_w : (((in_w / 32) + 1) * 32);
  int pad_h = (in_h % 32 == 0) ? in_h : (((in_h / 32) + 1) * 32);
  size_t pad_plane = (size_t)pad_w * pad_h;
  size_t total_floats = 3 * pad_plane;
  size_t plane_src = (size_t)in_w * in_h;

  std::vector<float> in_vals(total_floats, 0.0f);
  for (int c = 0; c < 3; ++c) {
    size_t c_src = (size_t)c * plane_src;
    size_t c_dst = (size_t)c * pad_plane;
    for (int y = 0; y < in_h; ++y) {
      for (int x = 0; x < in_w; ++x) {
        in_vals[c_dst + (size_t)y * pad_w + x] = (float)tensor_vec[c_src + (size_t)y * in_w + x];
      }
    }
  }

  int64_t in_shape[4] = {1, 3, pad_h, pad_w};
  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(in_tensor);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    Rcpp::stop("CRAFT text detection inference failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensor, &shape_info);
  size_t num_dims = 0;
  (void)ort->GetDimensionsCount(shape_info, &num_dims);
  std::vector<int64_t> out_dims(num_dims);
  (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);

  int out_h = pad_h / 2;
  int out_w = pad_w / 2;
  bool is_nhwc = true;
  if (num_dims == 4) {
    if (out_dims[3] == 2) {
      is_nhwc = true;
      out_h = (int)out_dims[1];
      out_w = (int)out_dims[2];
    } else if (out_dims[1] == 2) {
      is_nhwc = false;
      out_h = (int)out_dims[2];
      out_w = (int)out_dims[3];
    }
  }

  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  Rcpp::NumericMatrix text_map(in_w, in_h);
  Rcpp::NumericMatrix link_map(in_w, in_h);

  auto get_val = [&](int c, int px, int py) -> float {
    if (px < 0) px = 0;
    if (px >= out_w) px = out_w - 1;
    if (py < 0) py = 0;
    if (py >= out_h) py = out_h - 1;
    if (is_nhwc) {
      return out_data[((size_t)py * out_w + px) * 2 + c];
    } else {
      return out_data[(size_t)c * ((size_t)out_h * out_w) + (size_t)py * out_w + px];
    }
  };

  for (int y = 0; y < in_h; ++y) {
    float oy = (float)y * (float)out_h / (float)pad_h;
    int y0 = (int)std::floor(oy);
    int y1 = std::min(y0 + 1, out_h - 1);
    float wy = oy - (float)y0;

    for (int x = 0; x < in_w; ++x) {
      float ox = (float)x * (float)out_w / (float)pad_w;
      int x0 = (int)std::floor(ox);
      int x1 = std::min(x0 + 1, out_w - 1);
      float wx = ox - (float)x0;

      // Bilinear interpolation for text (c=0)
      float t00 = get_val(0, x0, y0);
      float t10 = get_val(0, x1, y0);
      float t01 = get_val(0, x0, y1);
      float t11 = get_val(0, x1, y1);
      float vt = (1.0f - wx) * (1.0f - wy) * t00 +
                 wx * (1.0f - wy) * t10 +
                 (1.0f - wx) * wy * t01 +
                 wx * wy * t11;
      text_map(x, y) = (double)vt;

      // Bilinear interpolation for link (c=1)
      float l00 = get_val(1, x0, y0);
      float l10 = get_val(1, x1, y0);
      float l01 = get_val(1, x0, y1);
      float l11 = get_val(1, x1, y1);
      float vl = (1.0f - wx) * (1.0f - wy) * l00 +
                 wx * (1.0f - wy) * l10 +
                 (1.0f - wx) * wy * l01 +
                 wx * wy * l11;
      link_map(x, y) = (double)vl;
    }
  }

  ort->ReleaseValue(out_tensor);

  return Rcpp::List::create(
    Rcpp::Named("score_text") = text_map,
    Rcpp::Named("score_link") = link_map
  );
}

// [[Rcpp::export]]
Rcpp::List run_ocr_rec_cpp(
    Rcpp::NumericVector crops_vec,
    int batch_size,
    int crop_w,
    int crop_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1,
    Rcpp::Nullable<Rcpp::IntegerVector> allowed_ids = R_NilValue
) {
  if (batch_size <= 0) return Rcpp::List::create();

  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  size_t total_floats = (size_t)batch_size * 3 * crop_h * crop_w;
  std::vector<float> in_vals;
  sexp_to_float(crops_vec, in_vals, total_floats);

  int64_t in_shape[4] = {batch_size, 3, crop_h, crop_w};
  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(in_tensor);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    Rcpp::stop("OCR text recognition inference failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensor, &shape_info);
  size_t num_dims = 0;
  (void)ort->GetDimensionsCount(shape_info, &num_dims);
  std::vector<int64_t> out_dims(num_dims);
  (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);

  int T = (int)out_dims[1];
  int C = (int)out_dims[2];

  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  Rcpp::List results(batch_size);

  // Optional character allow-list (class indices; the CTC blank 0 is always allowed).
  std::vector<char> allow_mask;
  bool use_mask = false;
  if (allowed_ids.isNotNull()) {
    Rcpp::IntegerVector ai(allowed_ids.get());
    allow_mask.assign(C, 0);
    allow_mask[0] = 1;
    for (int i = 0; i < ai.size(); ++i) {
      if (ai[i] > 0 && ai[i] < C) allow_mask[ai[i]] = 1;
    }
    use_mask = true;
  }

  for (int b = 0; b < batch_size; ++b) {
    size_t b_off = (size_t)b * T * C;
    std::vector<int> char_ids;
    std::vector<double> char_probs;
    int prev_c = -1;

    for (int t = 0; t < T; ++t) {
      size_t t_off = b_off + (size_t)t * C;
      int max_c = 0;
      float max_val = out_data[t_off];
      for (int c = 1; c < C; ++c) {
        if (use_mask && !allow_mask[c]) continue;
        float val = out_data[t_off + c];
        if (val > max_val) {
          max_val = val;
          max_c = c;
        }
      }

      float sum_val = 0.0f, sum_allowed = 0.0f;
      for (int c = 0; c < C; ++c) {
        float val = out_data[t_off + c];
        sum_val += val;
        if (!use_mask || allow_mask[c]) sum_allowed += val;
      }
      float prob = 0.0f;
      if (std::abs(sum_val - 1.0f) < 0.1f) {
        // Softmax outputs; with an allow-list, renormalise over the allowed classes.
        prob = use_mask ? ((sum_allowed > 0.0f) ? (max_val / sum_allowed) : 0.0f) : max_val;
      } else {
        float sum_exp = 0.0f;
        for (int c = 0; c < C; ++c) {
          if (use_mask && !allow_mask[c]) continue;
          sum_exp += std::exp(out_data[t_off + c] - max_val);
        }
        prob = (sum_exp > 0.0f) ? (1.0f / sum_exp) : 0.0f;
      }

      if (max_c != 0 && max_c != prev_c) {
        char_ids.push_back(max_c);
        char_probs.push_back((double)prob);
      }
      prev_c = max_c;
    }

    double mean_score = 0.0;
    if (!char_probs.empty()) {
      double sum_p = 0.0;
      for (double p : char_probs) sum_p += p;
      mean_score = sum_p / (double)char_probs.size();
    }

    results[b] = Rcpp::List::create(
      Rcpp::Named("char_ids") = char_ids,
      Rcpp::Named("char_probs") = char_probs,
      Rcpp::Named("score") = mean_score
    );
  }

  ort->ReleaseValue(out_tensor);
  return results;
}

// Batched image classifier for OCR helpers (e.g. PP-LCNet text-line orientation).
// Input: NCHW tensor of `batch_size` crops of crop_h x crop_w. Output: batch_size x K
// matrix of class probabilities (softmax applied when the model returns logits).
// [[Rcpp::export]]
Rcpp::NumericMatrix run_ocr_cls_cpp(
    Rcpp::NumericVector crops_vec,
    int batch_size,
    int crop_w,
    int crop_h,
    std::string model_path,
    std::string lib_path,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  if (batch_size <= 0) return Rcpp::NumericMatrix(0, 0);

  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs = get_or_create_cached_session(ort, model_path, num_threads, use_gpu, device_id);
  OrtSession* session = cs.session;
  OrtMemoryInfo* memory_info = cs.mem_info;

  std::vector<std::string> in_names_str, out_names_str;
  std::vector<const char*> in_names, out_names;
  get_session_io_names(ort, session, in_names_str, in_names, out_names_str, out_names);

  size_t total_floats = (size_t)batch_size * 3 * crop_h * crop_w;
  std::vector<float> in_vals;
  sexp_to_float(crops_vec, in_vals, total_floats);

  int64_t in_shape[4] = {batch_size, 3, crop_h, crop_w};
  OrtValue* in_tensor = NULL;
  (void)ort->CreateTensorWithDataAsOrtValue(
    memory_info, in_vals.data(), total_floats * sizeof(float),
    in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &in_tensor
  );

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  OrtValue* out_tensor = NULL;
  OrtStatus* status = ort->Run(
    session, run_options, in_names.data(), (const OrtValue* const*)&in_tensor,
    1, out_names.data(), 1, &out_tensor
  );
  ort->ReleaseRunOptions(run_options);
  ort->ReleaseValue(in_tensor);

  if (status != NULL) {
    std::string msg = ort->GetErrorMessage(status);
    ort->ReleaseStatus(status);
    Rcpp::stop("OCR classifier inference failed: " + msg);
  }

  OrtTensorTypeAndShapeInfo* shape_info = NULL;
  (void)ort->GetTensorTypeAndShape(out_tensor, &shape_info);
  size_t num_dims = 0;
  (void)ort->GetDimensionsCount(shape_info, &num_dims);
  std::vector<int64_t> out_dims(num_dims);
  (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);
  ort->ReleaseTensorTypeAndShapeInfo(shape_info);

  int K = (int)out_dims[num_dims - 1];
  float* out_data = NULL;
  (void)ort->GetTensorMutableData(out_tensor, (void**)&out_data);

  Rcpp::NumericMatrix probs(batch_size, K);
  for (int b = 0; b < batch_size; ++b) {
    const float* row = out_data + (size_t)b * K;
    float sum_val = 0.0f, max_val = row[0];
    bool nonneg = true;
    for (int k = 0; k < K; ++k) {
      sum_val += row[k];
      if (row[k] > max_val) max_val = row[k];
      if (row[k] < 0.0f) nonneg = false;
    }
    if (nonneg && std::abs(sum_val - 1.0f) < 0.05f) {
      for (int k = 0; k < K; ++k) probs(b, k) = row[k];
    } else {
      double se = 0.0;
      for (int k = 0; k < K; ++k) se += std::exp((double)row[k] - max_val);
      for (int k = 0; k < K; ++k) probs(b, k) = std::exp((double)row[k] - max_val) / se;
    }
  }

  ort->ReleaseValue(out_tensor);
  return probs;
}

// [[Rcpp::export]]
Rcpp::List run_trocr_rec_cpp(
    Rcpp::NumericVector crops_vec,
    int batch_size,
    std::string encoder_path,
    std::string decoder_path,
    std::string lib_path,
    int max_length = 32,
    int num_threads = 0,
    bool use_gpu = false,
    int device_id = -1
) {
  if (batch_size <= 0) return Rcpp::List::create();

  const OrtApi* ort = get_ort_api(lib_path);
  CachedSession cs_enc = get_or_create_cached_session(ort, encoder_path, num_threads, use_gpu, device_id);
  CachedSession cs_dec = get_or_create_cached_session(ort, decoder_path, num_threads, use_gpu, device_id);
  OrtSession* session_enc = cs_enc.session;
  OrtSession* session_dec = cs_dec.session;
  OrtMemoryInfo* memory_info = cs_enc.mem_info;

  OrtRunOptions* run_options = NULL;
  (void)ort->CreateRunOptions(&run_options);
  (void)ort->RunOptionsSetRunLogSeverityLevel(run_options, ORT_LOGGING_LEVEL_ERROR);

  size_t floats_per_crop = (size_t)3 * 384 * 384;
  Rcpp::List results(batch_size);

  const char* enc_in_names[] = {"pixel_values"};
  const char* enc_out_names[] = {"last_hidden_state"};
  const char* dec_in_names[] = {"input_ids", "encoder_hidden_states"};
  const char* dec_out_names[] = {"logits"};

  int64_t enc_in_shape[4] = {1, 3, 384, 384};

  for (int b = 0; b < batch_size; ++b) {
    size_t b_off = (size_t)b * floats_per_crop;
    std::vector<float> in_vals(floats_per_crop);
    for (size_t i = 0; i < floats_per_crop; ++i) {
      in_vals[i] = (float)crops_vec[b_off + i];
    }

    OrtValue* enc_in_tensor = NULL;
    (void)ort->CreateTensorWithDataAsOrtValue(
      memory_info, in_vals.data(), floats_per_crop * sizeof(float),
      enc_in_shape, 4, ONNX_TENSOR_ELEMENT_DATA_TYPE_FLOAT, &enc_in_tensor
    );

    OrtValue* enc_out_tensor = NULL;
    OrtStatus* st_enc = ort->Run(
      session_enc, run_options, enc_in_names, (const OrtValue* const*)&enc_in_tensor,
      1, enc_out_names, 1, &enc_out_tensor
    );
    ort->ReleaseValue(enc_in_tensor);

    if (st_enc != NULL) {
      std::string msg = ort->GetErrorMessage(st_enc);
      ort->ReleaseStatus(st_enc);
      ort->ReleaseRunOptions(run_options);
      Rcpp::stop("TrOCR encoder inference failed: " + msg);
    }

    // Autoregressive token generation loop
    std::vector<int64_t> current_ids = { 2 }; // decoder_start_token_id = 2 (</s>)
    std::vector<int> generated_tokens;
    std::vector<double> token_probs;

    for (int step = 0; step < max_length; ++step) {
      int64_t ids_shape[2] = {1, (int64_t)current_ids.size()};
      OrtValue* ids_tensor = NULL;
      (void)ort->CreateTensorWithDataAsOrtValue(
        memory_info, current_ids.data(), current_ids.size() * sizeof(int64_t),
        ids_shape, 2, ONNX_TENSOR_ELEMENT_DATA_TYPE_INT64, &ids_tensor
      );

      const OrtValue* dec_in_tensors[2] = {ids_tensor, enc_out_tensor};
      OrtValue* dec_out_tensor = NULL;
      OrtStatus* st_dec = ort->Run(
        session_dec, run_options, dec_in_names, dec_in_tensors,
        2, dec_out_names, 1, &dec_out_tensor
      );
      ort->ReleaseValue(ids_tensor);

      if (st_dec != NULL) {
        std::string msg = ort->GetErrorMessage(st_dec);
        ort->ReleaseStatus(st_dec);
        ort->ReleaseValue(enc_out_tensor);
        ort->ReleaseRunOptions(run_options);
        Rcpp::stop("TrOCR decoder inference failed: " + msg);
      }

      OrtTensorTypeAndShapeInfo* shape_info = NULL;
      (void)ort->GetTensorTypeAndShape(dec_out_tensor, &shape_info);
      size_t num_dims = 0;
      (void)ort->GetDimensionsCount(shape_info, &num_dims);
      std::vector<int64_t> out_dims(num_dims);
      (void)ort->GetDimensions(shape_info, out_dims.data(), num_dims);
      ort->ReleaseTensorTypeAndShapeInfo(shape_info);

      int64_t V = (num_dims >= 3) ? out_dims[2] : 64044;
      float* logits_data = NULL;
      (void)ort->GetTensorMutableData(dec_out_tensor, (void**)&logits_data);

      size_t last_offset = ((size_t)current_ids.size() - 1) * (size_t)V;

      int best_id = 0;
      float best_val = logits_data[last_offset];
      for (int64_t v = 1; v < V; ++v) {
        float val = logits_data[last_offset + (size_t)v];
        if (val > best_val) {
          best_val = val;
          best_id = (int)v;
        }
      }

      float sum_exp = 0.0f;
      for (int64_t v = 0; v < V; ++v) {
        sum_exp += std::exp(logits_data[last_offset + (size_t)v] - best_val);
      }
      double prob = (sum_exp > 0.0f) ? (1.0 / (double)sum_exp) : 0.0;

      ort->ReleaseValue(dec_out_tensor);

      // eos_token_id = 2
      if (best_id == 2) {
        break;
      }
      // bos = 0, pad = 1: append to context for next step, but do not record as visible character
      if (best_id == 0 || best_id == 1) {
        current_ids.push_back((int64_t)best_id);
        continue;
      }

      current_ids.push_back((int64_t)best_id);
      generated_tokens.push_back(best_id);
      token_probs.push_back(prob);
    }

    ort->ReleaseValue(enc_out_tensor);

    double mean_score = 0.0;
    if (!token_probs.empty()) {
      double sum_p = 0.0;
      for (double p : token_probs) sum_p += p;
      mean_score = sum_p / (double)token_probs.size();
    }

    results[b] = Rcpp::List::create(
      Rcpp::Named("token_ids") = generated_tokens,
      Rcpp::Named("token_probs") = token_probs,
      Rcpp::Named("score") = mean_score
    );
  }

  ort->ReleaseRunOptions(run_options);
  return results;
}

// [[Rcpp::export]]
void remap_labels_cpp(Rcpp::IntegerMatrix labels, Rcpp::IntegerVector keep_ids) {
  int N = labels.nrow() * labels.ncol();
  int* p = INTEGER(labels);
  int max_keep = 0;
  for (int i = 0; i < keep_ids.size(); ++i) {
    if (keep_ids[i] > max_keep) max_keep = keep_ids[i];
  }
  std::vector<int> lut(max_keep + 1, 0);
  for (int i = 0; i < keep_ids.size(); ++i) {
    int id = keep_ids[i];
    if (id > 0 && id <= max_keep) lut[id] = i + 1;
  }
  #pragma omp parallel for schedule(static) if(N > 50000)
  for (int i = 0; i < N; ++i) {
    int id = p[i];
    if (id > 0) {
      p[i] = (id <= max_keep) ? lut[id] : 0;
    }
  }
}




