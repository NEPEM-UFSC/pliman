#define STB_IMAGE_IMPLEMENTATION
#if defined(__MINGW32__) && defined(__x86_64__)
#define STBI_MINGW_ENABLE_SSE2
#endif
#define STB_IMAGE_IMPLEMENTATION
#include "stb_image.h"

#define STB_IMAGE_WRITE_IMPLEMENTATION
#include "stb_image_write.h"

#include "font8x8_basic.h"
#include "font8x16.h"
#include "font3x5.h"

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

#include <Rcpp.h>
#include <string>
#include <vector>
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdint>

using namespace Rcpp;

#pragma pack(push, 1)
struct TIFFTag {
  uint16_t tag;
  uint16_t type;
  uint32_t count;
  uint32_t value_offset;
};
#pragma pack(pop)

static bool write_tiff_cpp_impl(const std::string& filename, int w, int h, int channels, const unsigned char* data) {
  FILE* f = fopen(filename.c_str(), "wb");
  if (!f) return false;

  uint32_t spp = (channels >= 3) ? 3 : 1;
  uint32_t total_bytes = static_cast<uint32_t>(w) * h * spp;
  uint32_t ifd_offset = 8 + total_bytes;

  // Header (Little Endian "II")
  uint8_t header[8] = {
    'I', 'I', 42, 0,
    static_cast<uint8_t>(ifd_offset & 0xff),
    static_cast<uint8_t>((ifd_offset >> 8) & 0xff),
    static_cast<uint8_t>((ifd_offset >> 16) & 0xff),
    static_cast<uint8_t>((ifd_offset >> 24) & 0xff)
  };
  fwrite(header, 1, 8, f);

  // Write uncompressed pixel payload
  fwrite(data, 1, total_bytes, f);

  // IFD (9 tags)
  uint16_t num_tags = 9;
  fwrite(&num_tags, 1, 2, f);

  TIFFTag tags[9] = {
    {256, 4, 1, static_cast<uint32_t>(w)},           // ImageWidth
    {257, 4, 1, static_cast<uint32_t>(h)},           // ImageLength
    {258, 3, 1, 8},                                  // BitsPerSample
    {259, 3, 1, 1},                                  // Compression (1 = None)
    {262, 3, 1, static_cast<uint32_t>(spp == 1 ? 1 : 2)}, // Photometric (1 = Gray, 2 = RGB)
    {273, 4, 1, 8},                                  // StripOffsets
    {277, 3, 1, spp},                                // SamplesPerPixel
    {278, 4, 1, static_cast<uint32_t>(h)},           // RowsPerStrip
    {279, 4, 1, total_bytes}                         // StripByteCounts
  };
  fwrite(tags, sizeof(TIFFTag), 9, f);

  uint32_t next_ifd = 0;
  fwrite(&next_ifd, 1, 4, f);

  fclose(f);
  return true;
}

static bool read_tiff_cpp_impl(const std::string& filename, int& w, int& h, int& channels, std::vector<unsigned char>& out_data) {
  FILE* f = fopen(filename.c_str(), "rb");
  if (!f) return false;

  uint8_t hdr[8];
  if (fread(hdr, 1, 8, f) != 8) { fclose(f); return false; }

  bool little_endian = (hdr[0] == 'I' && hdr[1] == 'I');
  uint16_t version = little_endian ? (hdr[2] | (hdr[3] << 8)) : (hdr[3] | (hdr[2] << 8));
  if (version != 42) { fclose(f); return false; }

  uint32_t ifd_offset = little_endian ?
    (hdr[4] | (hdr[5] << 8) | (hdr[6] << 16) | (hdr[7] << 24)) :
    (hdr[7] | (hdr[6] << 8) | (hdr[5] << 16) | (hdr[4] << 24));

  fseek(f, ifd_offset, SEEK_SET);
  uint16_t num_tags = 0;
  if (fread(&num_tags, 1, 2, f) != 2) { fclose(f); return false; }
  if (!little_endian) num_tags = (num_tags >> 8) | (num_tags << 8);

  uint32_t width = 0, height = 0, spp = 1, strip_offset = 0, compression = 1;

  for (uint16_t i = 0; i < num_tags; ++i) {
    TIFFTag tag;
    if (fread(&tag, 1, 12, f) != 12) break;
    if (!little_endian) {
      tag.tag = (tag.tag >> 8) | (tag.tag << 8);
      tag.type = (tag.type >> 8) | (tag.type << 8);
      tag.count = ((tag.count >> 24) & 0xff) | ((tag.count >> 8) & 0xff00) |
                  ((tag.count << 8) & 0xff0000) | ((tag.count << 24) & 0xff000000);
      tag.value_offset = ((tag.value_offset >> 24) & 0xff) | ((tag.value_offset >> 8) & 0xff00) |
                         ((tag.value_offset << 8) & 0xff0000) | ((tag.value_offset << 24) & 0xff000000);
    }

    if (tag.tag == 256) width = tag.value_offset;          // ImageWidth
    else if (tag.tag == 257) height = tag.value_offset;     // ImageLength
    else if (tag.tag == 259) compression = tag.value_offset;// Compression
    else if (tag.tag == 273) strip_offset = tag.value_offset;// StripOffsets
    else if (tag.tag == 277) spp = tag.value_offset;        // SamplesPerPixel
  }

  if (width == 0 || height == 0 || strip_offset == 0 || compression != 1) {
    fclose(f);
    return false;
  }

  w = static_cast<int>(width);
  h = static_cast<int>(height);
  channels = (spp >= 3) ? 3 : 1;

  fseek(f, strip_offset, SEEK_SET);
  std::size_t total_bytes = static_cast<std::size_t>(w) * h * spp;
  out_data.resize(total_bytes);
  size_t read_bytes = fread(out_data.data(), 1, total_bytes, f);
  fclose(f);

  return read_bytes == total_bytes;
}

// [[Rcpp::export]]
SEXP read_image_cpp(std::string filename) {
  int w = 0, h = 0, channels = 0;
  unsigned char *data = nullptr;
  std::vector<unsigned char> tiff_buf;

  std::size_t dot_pos = filename.find_last_of(".");
  std::string ext = (dot_pos != std::string::npos) ? filename.substr(dot_pos + 1) : "";
  std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

  bool is_tiff = (ext == "tif" || ext == "tiff");
  bool tiff_read_success = false;

  if (is_tiff) {
    tiff_read_success = read_tiff_cpp_impl(filename, w, h, channels, tiff_buf);
    if (tiff_read_success) {
      data = tiff_buf.data();
    }
  }

  if (!data) {
    data = stbi_load(filename.c_str(), &w, &h, &channels, 0);
  }

  if (!data) {
    std::string err_msg = stbi_failure_reason() ? stbi_failure_reason() : "Unknown STB/TIFF error";
    Rcpp::stop("Failed to read image '" + filename + "': " + err_msg);
  }

  int n_channels = (channels >= 4) ? 4 : ((channels == 3) ? 3 : 1);
  std::size_t total_pixels = static_cast<std::size_t>(w) * static_cast<std::size_t>(h);
  std::size_t total_size = total_pixels * n_channels;

  RawVector out(total_size);
  unsigned char* p_out = reinterpret_cast<unsigned char*>(out.begin());

  if (n_channels >= 3) {
    std::size_t wh = static_cast<std::size_t>(w) * h;
    unsigned char* pR = p_out;
    unsigned char* pG = p_out + wh;
    unsigned char* pB = p_out + 2 * wh;
    unsigned char* pA = (n_channels >= 4) ? (p_out + 3 * wh) : nullptr;
    #pragma omp parallel for if(total_pixels > 50000)
    for (int y = 0; y < h; ++y) {
      const unsigned char* src_row = data + static_cast<std::size_t>(y) * w * channels;
      std::size_t dst_offset = static_cast<std::size_t>(y) * w;
      for (int x = 0; x < w; ++x) {
        pR[dst_offset + x] = src_row[x * channels + 0];
        pG[dst_offset + x] = src_row[x * channels + 1];
        pB[dst_offset + x] = src_row[x * channels + 2];
        if (pA) {
          pA[dst_offset + x] = src_row[x * channels + 3];
        }
      }
    }
  } else {
    #pragma omp parallel for collapse(2) if(total_pixels > 50000)
    for (int y = 0; y < h; ++y) {
      for (int x = 0; x < w; ++x) {
        std::size_t r_idx = x + static_cast<std::size_t>(w) * y;
        std::size_t stb_idx = static_cast<std::size_t>(y) * w + x;
        p_out[r_idx] = data[stb_idx];
      }
    }
  }

  if (!tiff_read_success) {
    stbi_image_free(data);
  }

  if (n_channels >= 3) {
    out.attr("dim") = IntegerVector::create(w, h, n_channels);
  } else {
    out.attr("dim") = IntegerVector::create(w, h);
  }
  out.attr("class") = CharacterVector::create("image", "array");
  out.attr("colormode") = (n_channels >= 3) ? "Color" : "Grayscale";

  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector preprocess_yolo_file_cpp(
    std::string filename,
    int target_size = 640,
    std::string interpolation = "bilinear"
) {
  int w = 0, h = 0, channels = 0;
  unsigned char *data = nullptr;
  std::vector<unsigned char> tiff_buf;

  std::size_t dot_pos = filename.find_last_of(".");
  std::string ext = (dot_pos != std::string::npos) ? filename.substr(dot_pos + 1) : "";
  std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

  bool is_tiff = (ext == "tif" || ext == "tiff");
  bool tiff_read_success = false;

  if (is_tiff) {
    tiff_read_success = read_tiff_cpp_impl(filename, w, h, channels, tiff_buf);
    if (tiff_read_success) {
      data = tiff_buf.data();
    }
  }

  if (!data) {
    // Force 3 channels (RGB) directly from STB
    data = stbi_load(filename.c_str(), &w, &h, &channels, 3);
    if (data) channels = 3;
  }

  if (!data) {
    std::string err_msg = stbi_failure_reason() ? stbi_failure_reason() : "Unknown STB/TIFF error";
    Rcpp::stop("Failed to read image '" + filename + "': " + err_msg);
  }

  float gain = std::min((float)target_size / (float)w, (float)target_size / (float)h);
  int new_w = std::max(1, (int)std::round(w * gain));
  int new_h = std::max(1, (int)std::round(h * gain));
  float pad_x = ((float)target_size - (float)new_w) / 2.0f;
  float pad_y = ((float)target_size - (float)new_h) / 2.0f;
  int x1 = (int)std::floor(pad_x);
  int y1 = (int)std::floor(pad_y);

  size_t plane_size = (size_t)target_size * target_size;
  size_t total_floats = 3 * plane_size;
  Rcpp::NumericVector out_tensor(total_floats);
  double* p_tensor = out_tensor.begin();

  // Fill with standard YOLO letterbox padding value (114 / 255)
  double fill_val = 114.0 / 255.0;
  std::fill(p_tensor, p_tensor + total_floats, fill_val);

  double* pR = p_tensor;
  double* pG = p_tensor + plane_size;
  double* pB = p_tensor + 2 * plane_size;
  size_t row_stride = (size_t)w * channels;

  std::string interp_mode = interpolation;
  std::transform(interp_mode.begin(), interp_mode.end(), interp_mode.begin(), ::tolower);

  if (interp_mode == "nearest") {
    float r_scale_x = (float)w / (float)new_w;
    float r_scale_y = (float)h / (float)new_h;

    #pragma omp parallel for schedule(static) if(new_h * new_w > 10000)
    for (int y = 0; y < new_h; ++y) {
      int src_y = std::min(h - 1, (int)std::floor(y * r_scale_y));
      const unsigned char* src_row = data + static_cast<size_t>(src_y) * row_stride;
      int dst_row_idx = (y1 + y) * target_size + x1;
      if (channels >= 3) {
        for (int x = 0; x < new_w; ++x) {
          int src_x = std::min(w - 1, (int)std::floor(x * r_scale_x));
          const unsigned char* px = src_row + src_x * channels;
          int dst_idx = dst_row_idx + x;
          pR[dst_idx] = px[0] / 255.0;
          pG[dst_idx] = px[1] / 255.0;
          pB[dst_idx] = px[2] / 255.0;
        }
      } else {
        for (int x = 0; x < new_w; ++x) {
          int src_x = std::min(w - 1, (int)std::floor(x * r_scale_x));
          double val = src_row[src_x] / 255.0;
          int dst_idx = dst_row_idx + x;
          pR[dst_idx] = val; pG[dst_idx] = val; pB[dst_idx] = val;
        }
      }
    }
  } else if (interp_mode == "lanczos" || interp_mode == "lanczos3") {
    // Lanczos-3 interpolation: L(x) = sinc(x) * sinc(x/3) for |x| < 3
    auto lanczos3_weight = [](float x) -> float {
      if (x == 0.0f) return 1.0f;
      float ax = std::fabs(x);
      if (ax >= 3.0f) return 0.0f;
      float pi_x = 3.14159265358979323846f * ax;
      return (std::sin(pi_x) / pi_x) * (std::sin(pi_x / 3.0f) / (pi_x / 3.0f));
    };

    struct LanczosWeight {
      int idx[6];
      float w[6];
    };
    std::vector<LanczosWeight> hw(new_w);
    for (int x = 0; x < new_w; ++x) {
      float src_x = ((float)x + 0.5f) / gain - 0.5f;
      int base_x = (int)std::floor(src_x);
      float sum_w = 0.0f;
      for (int k = 0; k < 6; ++k) {
        int ix = base_x - 2 + k;
        hw[x].idx[k] = std::max(0, std::min(w - 1, ix));
        float wt = lanczos3_weight(src_x - (float)ix);
        hw[x].w[k] = wt;
        sum_w += wt;
      }
      if (sum_w != 0.0f) {
        for (int k = 0; k < 6; ++k) hw[x].w[k] /= sum_w;
      }
    }

    #pragma omp parallel for schedule(static) if(new_h > 20)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      int base_y = (int)std::floor(src_y);
      int vy_idx[6];
      float vy_w[6];
      float sum_wy = 0.0f;
      for (int k = 0; k < 6; ++k) {
        int iy = base_y - 2 + k;
        vy_idx[k] = std::max(0, std::min(h - 1, iy));
        float wt = lanczos3_weight(src_y - (float)iy);
        vy_w[k] = wt;
        sum_wy += wt;
      }
      if (sum_wy != 0.0f) {
        for (int k = 0; k < 6; ++k) vy_w[k] /= sum_wy;
      }

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;

      for (int x = 0; x < new_w; ++x) {
        const LanczosWeight& h_w = hw[x];
        float sum_r = 0.0f, sum_g = 0.0f, sum_b = 0.0f;

        for (int ky = 0; ky < 6; ++ky) {
          const unsigned char* row_k = data + (size_t)vy_idx[ky] * row_stride;
          float wy = vy_w[ky];
          for (int kx = 0; kx < 6; ++kx) {
            float w_total = wy * h_w.w[kx];
            size_t off = (size_t)h_w.idx[kx] * channels;
            if (channels >= 3) {
              sum_r += w_total * row_k[off];
              sum_g += w_total * row_k[off + 1];
              sum_b += w_total * row_k[off + 2];
            } else {
              float v = w_total * row_k[off];
              sum_r += v; sum_g += v; sum_b += v;
            }
          }
        }

        size_t dst_idx = dst_base + x;
        pR[dst_idx] = std::max(0.0, std::min(1.0, (double)sum_r / 255.0));
        pG[dst_idx] = std::max(0.0, std::min(1.0, (double)sum_g / 255.0));
        pB[dst_idx] = std::max(0.0, std::min(1.0, (double)sum_b / 255.0));
      }
    }
  } else {
    // Default: Half-pixel Bilinear Interpolation (matches OpenCV cv2.INTER_LINEAR and PyTorch)
    struct HorizWeight {
      int x0;
      int x1_idx;
      float dx0;
      float dx1;
      size_t off00;
      size_t off10;
    };
    std::vector<HorizWeight> hw(new_w);
    for (int x = 0; x < new_w; ++x) {
      float src_x = ((float)x + 0.5f) / gain - 0.5f;
      if (src_x < 0.0f) src_x = 0.0f;
      if (src_x > (float)(w - 1)) src_x = (float)(w - 1);
      int x0 = (int)std::floor(src_x);
      int x1_idx = std::min(x0 + 1, w - 1);
      float dx = src_x - (float)x0;
      hw[x].x0 = x0;
      hw[x].x1_idx = x1_idx;
      hw[x].dx0 = 1.0f - dx;
      hw[x].dx1 = dx;
      hw[x].off00 = (size_t)x0 * channels;
      hw[x].off10 = (size_t)x1_idx * channels;
    }

    #pragma omp parallel for schedule(static) if(new_h > 30)
    for (int y = 0; y < new_h; ++y) {
      float src_y = ((float)y + 0.5f) / gain - 0.5f;
      if (src_y < 0.0f) src_y = 0.0f;
      if (src_y > (float)(h - 1)) src_y = (float)(h - 1);
      int y0 = (int)std::floor(src_y);
      int y1_idx = std::min(y0 + 1, h - 1);
      float dy1 = src_y - (float)y0;
      float dy0 = 1.0f - dy1;

      int dst_y = y1 + y;
      size_t dst_base = (size_t)dst_y * target_size + x1;
      const unsigned char* row0 = data + (size_t)y0 * row_stride;
      const unsigned char* row1 = data + (size_t)y1_idx * row_stride;

      if (channels >= 3) {
        for (int x = 0; x < new_w; ++x) {
          const HorizWeight& w_h = hw[x];
          float w00 = w_h.dx0 * dy0;
          float w10 = w_h.dx1 * dy0;
          float w01 = w_h.dx0 * dy1;
          float w11 = w_h.dx1 * dy1;

          size_t dst_idx = dst_base + x;
          pR[dst_idx] = (w00 * row0[w_h.off00]     + w10 * row0[w_h.off10]     + w01 * row1[w_h.off00]     + w11 * row1[w_h.off10])     / 255.0;
          pG[dst_idx] = (w00 * row0[w_h.off00 + 1] + w10 * row0[w_h.off10 + 1] + w01 * row1[w_h.off00 + 1] + w11 * row1[w_h.off10 + 1]) / 255.0;
          pB[dst_idx] = (w00 * row0[w_h.off00 + 2] + w10 * row0[w_h.off10 + 2] + w01 * row1[w_h.off00 + 2] + w11 * row1[w_h.off10 + 2]) / 255.0;
        }
      } else {
        for (int x = 0; x < new_w; ++x) {
          const HorizWeight& w_h = hw[x];
          float w00 = w_h.dx0 * dy0;
          float w10 = w_h.dx1 * dy0;
          float w01 = w_h.dx0 * dy1;
          float w11 = w_h.dx1 * dy1;

          size_t dst_idx = dst_base + x;
          double val = (w00 * row0[w_h.off00] + w10 * row0[w_h.off10] + w01 * row1[w_h.off00] + w11 * row1[w_h.off10]) / 255.0;
          pR[dst_idx] = val;
          pG[dst_idx] = val;
          pB[dst_idx] = val;
        }
      }
    }
  }

  if (!tiff_read_success) {
    stbi_image_free(data);
  }

  out_tensor.attr("gain") = gain;
  out_tensor.attr("pad_x") = pad_x;
  out_tensor.attr("pad_y") = pad_y;
  out_tensor.attr("orig_w") = w;
  out_tensor.attr("orig_h") = h;
  out_tensor.attr("target_size") = target_size;
  return out_tensor;
}

// [[Rcpp::export]]
SEXP rgb_buffer_to_image_cpp(Rcpp::RawVector raw_buf, int w, int h) {
  std::size_t total_pixels = static_cast<std::size_t>(w) * static_cast<std::size_t>(h);
  Rcpp::RawVector out(total_pixels * 3);
  const unsigned char* src = RAW(raw_buf);
  unsigned char* dst = RAW(out);

  #pragma omp parallel for collapse(2) if(total_pixels > 50000)
  for (int c = 0; c < 3; ++c) {
    for (int y = 0; y < h; ++y) {
      for (int x = 0; x < w; ++x) {
        std::size_t src_idx = (static_cast<std::size_t>(y) * w + x) * 3 + c;
        std::size_t dst_idx = x + static_cast<std::size_t>(w) * (y + static_cast<std::size_t>(h) * c);
        dst[dst_idx] = src[src_idx];
      }
    }
  }

  out.attr("dim") = Rcpp::IntegerVector::create(w, h, 3);
  out.attr("class") = Rcpp::CharacterVector::create("image", "array");
  out.attr("colormode") = "Color";
  return out;
}

// Inverse of rgb_buffer_to_image_cpp(): planar W x H x C image data (double in [0, 1]
// or [0, 255], integer, logical or raw) -> interleaved [3, W, H] raw buffer, the layout
// drawn on by draw_yolo_detections_bgr_cpp() and written by save_frame_bgr_cpp().
// Grayscale input is replicated to three channels; extra channels (alpha) are dropped.
// [[Rcpp::export]]
Rcpp::RawVector image_to_rgb_buffer_cpp(SEXP img) {
  SEXP dim_attr = Rf_getAttrib(img, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 2) Rcpp::stop("image_to_rgb_buffer_cpp: 2D or 3D array expected.");
  const int* d = INTEGER(dim_attr);
  const int w = d[0], h = d[1];
  const int nch = (Rf_length(dim_attr) >= 3) ? d[2] : 1;
  const std::size_t plane = (std::size_t)w * (std::size_t)h;
  Rcpp::RawVector out(plane * 3);
  unsigned char* dst = RAW(out);
  const int type = TYPEOF(img);
  double scale = 255.0;
  if (type == REALSXP) {
    const double* p = REAL(img);
    const std::size_t n = std::min<std::size_t>(plane * (std::size_t)nch, 4096);
    double mx = 0.0;
    for (std::size_t i = 0; i < n; ++i) if (p[i] > mx) mx = p[i];
    if (mx > 1.5) scale = 1.0;
  }
  if (type != RAWSXP && type != INTSXP && type != LGLSXP && type != REALSXP) {
    Rcpp::stop("image_to_rgb_buffer_cpp: unsupported storage type.");
  }
  // Data pointers are taken here, on the R thread; the parallel loop only reads them.
  const Rbyte* p_raw = (type == RAWSXP) ? RAW(img) : NULL;
  const int* p_int = (type == INTSXP) ? INTEGER(img) : ((type == LGLSXP) ? LOGICAL(img) : NULL);
  const double* p_dbl = (type == REALSXP) ? REAL(img) : NULL;
  #pragma omp parallel for schedule(static) if(plane > 50000)
  for (long long k = 0; k < (long long)plane; ++k) {
    for (int c = 0; c < 3; ++c) {
      const std::size_t src = (std::size_t)k + plane * (std::size_t)std::min(c, nch - 1);
      double v;
      if (p_raw) v = (double)p_raw[src];
      else if (p_dbl) v = p_dbl[src] * scale;
      else if (type == LGLSXP) v = p_int[src] ? 255.0 : 0.0;
      else v = (double)p_int[src];
      if (!(v > 0.0)) v = 0.0;
      if (v > 255.0) v = 255.0;
      dst[(std::size_t)k * 3 + c] = (unsigned char)(v + 0.5);
    }
  }
  out.attr("dim") = Rcpp::IntegerVector::create(3, w, h);
  return out;
}

// [[Rcpp::export]]
bool write_image_cpp(SEXP img_sexp, std::string filename, int quality = 95) {
  RawVector raw_vec;
  if (TYPEOF(img_sexp) == RAWSXP) {
    raw_vec = img_sexp;
  } else {
    NumericVector num_vec(img_sexp);
    std::size_t n = num_vec.size();
    raw_vec = RawVector(n);
    const double* p_in = num_vec.begin();
    unsigned char* p_out = reinterpret_cast<unsigned char*>(raw_vec.begin());

    #pragma omp parallel for schedule(static) if(n > 50000)
    for (std::size_t i = 0; i < n; ++i) {
      double val = p_in[i];
      if (val <= 0.0) {
        p_out[i] = 0;
      } else if (val >= 1.0 || val >= 255.0) {
        p_out[i] = 255;
      } else {
        p_out[i] = static_cast<unsigned char>(val <= 1.0 ? val * 255.0 + 0.5 : val);
      }
    }
    raw_vec.attr("dim") = num_vec.attr("dim");
  }

  IntegerVector dims = raw_vec.attr("dim");
  if (dims.size() < 2) {
    Rcpp::stop("Image provided to write_image_cpp must have 2D or 3D dimensions.");
  }

  int w = dims[0];
  int h = dims[1];
  int channels = (dims.size() >= 3) ? dims[2] : 1;
  int out_channels = (channels >= 4) ? 4 : ((channels == 3) ? 3 : 1);

  std::size_t total_pixels = static_cast<std::size_t>(w) * static_cast<std::size_t>(h);
  std::vector<unsigned char> interleaved(total_pixels * out_channels);
  const unsigned char* p_in = reinterpret_cast<const unsigned char*>(raw_vec.begin());

  if (out_channels == 4) {
    #pragma omp parallel for collapse(2) if(total_pixels > 50000)
    for (int y = 0; y < h; ++y) {
      for (int x = 0; x < w; ++x) {
        std::size_t stb_idx = (static_cast<std::size_t>(y) * w + x) * 4;
        for (int c = 0; c < 4; ++c) {
          std::size_t r_idx = x + static_cast<std::size_t>(w) * (y + static_cast<std::size_t>(h) * c);
          interleaved[stb_idx + c] = p_in[r_idx];
        }
      }
    }
  } else if (out_channels == 3) {
    #pragma omp parallel for collapse(2) if(total_pixels > 50000)
    for (int y = 0; y < h; ++y) {
      for (int x = 0; x < w; ++x) {
        std::size_t stb_idx = (static_cast<std::size_t>(y) * w + x) * 3;
        for (int c = 0; c < 3; ++c) {
          std::size_t r_idx = x + static_cast<std::size_t>(w) * (y + static_cast<std::size_t>(h) * c);
          interleaved[stb_idx + c] = p_in[r_idx];
        }
      }
    }
  } else {
    #pragma omp parallel for collapse(2) if(total_pixels > 50000)
    for (int y = 0; y < h; ++y) {
      for (int x = 0; x < w; ++x) {
        std::size_t stb_idx = static_cast<std::size_t>(y) * w + x;
        std::size_t r_idx = x + static_cast<std::size_t>(w) * y;
        interleaved[stb_idx] = p_in[r_idx];
      }
    }
  }

  std::size_t dot_pos = filename.find_last_of(".");
  std::string ext = (dot_pos != std::string::npos) ? filename.substr(dot_pos + 1) : "jpg";
  std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);

  int ret = 0;
  if (ext == "jpg" || ext == "jpeg") {
    if (out_channels == 4) {
      std::vector<unsigned char> rgb(total_pixels * 3);
      for (std::size_t i = 0; i < total_pixels; ++i) {
        rgb[i * 3 + 0] = interleaved[i * 4 + 0];
        rgb[i * 3 + 1] = interleaved[i * 4 + 1];
        rgb[i * 3 + 2] = interleaved[i * 4 + 2];
      }
      ret = stbi_write_jpg(filename.c_str(), w, h, 3, rgb.data(), quality);
    } else {
      ret = stbi_write_jpg(filename.c_str(), w, h, out_channels, interleaved.data(), quality);
    }
  } else if (ext == "png") {
    ret = stbi_write_png(filename.c_str(), w, h, out_channels, interleaved.data(), w * out_channels);
  } else if (ext == "bmp") {
    ret = stbi_write_bmp(filename.c_str(), w, h, out_channels, interleaved.data());
  } else if (ext == "tif" || ext == "tiff") {
    ret = write_tiff_cpp_impl(filename, w, h, out_channels, interleaved.data()) ? 1 : 0;
  } else {
    ret = stbi_write_png(filename.c_str(), w, h, out_channels, interleaved.data(), w * out_channels);
  }

  return ret != 0;
}

// Write several raw (planar W x H x C) images to files, encoding in parallel.
// The R objects are only read on the main thread; encoding/writing is R-free.
// Supported extensions: jpg/jpeg, png, bmp, tif/tiff (anything else -> png).
// [[Rcpp::export]]
Rcpp::LogicalVector write_images_batch_cpp(Rcpp::List imgs, Rcpp::CharacterVector files,
                                           int quality = 95) {
  int n = imgs.size();
  if (files.size() != n) Rcpp::stop("`imgs` and `files` must have the same length.");
  std::vector<const unsigned char*> ptrs(n, nullptr);
  std::vector<int> ws(n), hs(n), chs(n);
  std::vector<std::string> fn(n), exts(n);
  for (int i = 0; i < n; ++i) {
    SEXP im = imgs[i];
    if (TYPEOF(im) != RAWSXP) Rcpp::stop("write_images_batch_cpp() needs raw images.");
    Rcpp::IntegerVector d = Rf_getAttrib(im, R_DimSymbol);
    if (d.size() < 2) Rcpp::stop("Images must have 2D or 3D dimensions.");
    ptrs[i] = RAW(im);
    ws[i] = d[0]; hs[i] = d[1]; chs[i] = d.size() >= 3 ? d[2] : 1;
    fn[i] = Rcpp::as<std::string>(files[i]);
    std::size_t dp = fn[i].find_last_of(".");
    std::string e = (dp != std::string::npos) ? fn[i].substr(dp + 1) : "jpg";
    std::transform(e.begin(), e.end(), e.begin(), ::tolower);
    exts[i] = e;
  }
  std::vector<int> ok(n, 0);
  #pragma omp parallel for schedule(dynamic) if(n > 1)
  for (int i = 0; i < n; ++i) {
    int w = ws[i], h = hs[i], ch = chs[i];
    const std::string& e = exts[i];
    bool is_jpg = (e == "jpg" || e == "jpeg");
    int oc = (ch >= 4) ? (is_jpg ? 3 : 4) : ((ch == 3) ? 3 : 1);
    std::size_t np = static_cast<std::size_t>(w) * h;
    std::vector<unsigned char> il(np * oc);
    const unsigned char* p = ptrs[i];
    for (int c = 0; c < oc; ++c) {
      const unsigned char* pl = p + np * c;
      for (std::size_t k = 0; k < np; ++k) il[k * oc + c] = pl[k];
    }
    int ret = 0;
    if (is_jpg) {
      ret = stbi_write_jpg(fn[i].c_str(), w, h, oc, il.data(), quality);
    } else if (e == "bmp") {
      ret = stbi_write_bmp(fn[i].c_str(), w, h, oc, il.data());
    } else if (e == "tif" || e == "tiff") {
      ret = write_tiff_cpp_impl(fn[i], w, h, oc, il.data()) ? 1 : 0;
    } else {
      ret = stbi_write_png(fn[i].c_str(), w, h, oc, il.data(), w * oc);
    }
    ok[i] = ret != 0;
  }
  Rcpp::LogicalVector res(n);
  for (int i = 0; i < n; ++i) res[i] = ok[i] != 0;
  return res;
}

static inline void set_pixel_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, uint8_t r, uint8_t g, uint8_t b) {
  if (x >= 0 && x < orig_w && y >= 0 && y < orig_h) {
    size_t idx = (size_t)x * 3 + (size_t)y * ((size_t)3 * orig_w);
    p[idx]     = r;
    p[idx + 1] = g;
    p[idx + 2] = b;
  }
}

static inline void blend_pixel_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, uint8_t r, uint8_t g, uint8_t b, float alpha) {
  if (x >= 0 && x < orig_w && y >= 0 && y < orig_h) {
    size_t idx = (size_t)x * 3 + (size_t)y * ((size_t)3 * orig_w);
    int a = (int)std::round(alpha * 256.0f);
    int inv_a = 256 - a;
    p[idx]     = (uint8_t)(((int)p[idx]     * inv_a + (int)r * a) >> 8);
    p[idx + 1] = (uint8_t)(((int)p[idx + 1] * inv_a + (int)g * a) >> 8);
    p[idx + 2] = (uint8_t)(((int)p[idx + 2] * inv_a + (int)b * a) >> 8);
  }
}

static void fill_rect_rgb(unsigned char* p, int orig_w, int orig_h, int x1, int y1, int x2, int y2, uint8_t r, uint8_t g, uint8_t b) {
  x1 = std::max(0, std::min(x1, orig_w - 1));
  x2 = std::max(0, std::min(x2, orig_w - 1));
  y1 = std::max(0, std::min(y1, orig_h - 1));
  y2 = std::max(0, std::min(y2, orig_h - 1));
  if (x1 > x2) std::swap(x1, x2);
  if (y1 > y2) std::swap(y1, y2);

  for (int y = y1; y <= y2; ++y) {
    size_t row_start = (size_t)y * ((size_t)3 * orig_w);
    for (int x = x1; x <= x2; ++x) {
      size_t idx = (size_t)x * 3 + row_start;
      p[idx]     = r;
      p[idx + 1] = g;
      p[idx + 2] = b;
    }
  }
}

static void fill_rect_alpha_rgb(unsigned char* p, int orig_w, int orig_h, int x1, int y1, int x2, int y2, uint8_t r, uint8_t g, uint8_t b, float alpha = 0.3f) {
  x1 = std::max(0, std::min(x1, orig_w - 1));
  x2 = std::max(0, std::min(x2, orig_w - 1));
  y1 = std::max(0, std::min(y1, orig_h - 1));
  y2 = std::max(0, std::min(y2, orig_h - 1));
  if (x1 > x2) std::swap(x1, x2);
  if (y1 > y2) std::swap(y1, y2);

  int a = (int)std::round(std::max(0.0f, std::min(1.0f, alpha)) * 256.0f);
  int inv_a = 256 - a;

  for (int y = y1; y <= y2; ++y) {
    size_t row_start = (size_t)y * ((size_t)3 * orig_w);
    for (int x = x1; x <= x2; ++x) {
      size_t idx = (size_t)x * 3 + row_start;
      p[idx]     = (uint8_t)(((int)p[idx]     * inv_a + (int)r * a) >> 8);
      p[idx + 1] = (uint8_t)(((int)p[idx + 1] * inv_a + (int)g * a) >> 8);
      p[idx + 2] = (uint8_t)(((int)p[idx + 2] * inv_a + (int)b * a) >> 8);
    }
  }
}

static void draw_box_rgb(unsigned char* p, int orig_w, int orig_h, int x1, int y1, int x2, int y2, int lwd, uint8_t r, uint8_t g, uint8_t b) {
  for (int t = 0; t < lwd; ++t) {
    fill_rect_rgb(p, orig_w, orig_h, x1, y1 + t, x2, y1 + t, r, g, b);
    fill_rect_rgb(p, orig_w, orig_h, x1, y2 - t, x2, y2 - t, r, g, b);
    fill_rect_rgb(p, orig_w, orig_h, x1 + t, y1, x1 + t, y2, r, g, b);
    fill_rect_rgb(p, orig_w, orig_h, x2 - t, y1, x2 - t, y2, r, g, b);
  }
}

static void draw_char_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, char ch, double scale, uint8_t r, uint8_t g, uint8_t b) {
  uint8_t c = (uint8_t)ch;
  if (c > 127) c = '?';
  const unsigned char* glyph = font8x8_basic[c];

  for (int row = 0; row < 8; ++row) {
    unsigned char byte = glyph[row];
    int py0 = (int)std::floor(row * scale);
    int py1 = (int)std::floor((row + 1) * scale) - 1;
    if (py1 < py0) py1 = py0;

    for (int col = 0; col < 8; ++col) {
      if ((byte >> col) & 1) {
        int px0 = (int)std::floor(col * scale);
        int px1 = (int)std::floor((col + 1) * scale) - 1;
        if (px1 < px0) px1 = px0;

        fill_rect_rgb(p, orig_w, orig_h, x + px0, y + py0, x + px1, y + py1, r, g, b);
      }
    }
  }
}

static void draw_text_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, const std::string& text, double scale, uint8_t r, uint8_t g, uint8_t b) {
  int cur_x = x;
  int step = std::max(1, (int)std::round(8.0 * scale));
  for (size_t i = 0; i < text.size(); ++i) {
    draw_char_rgb(p, orig_w, orig_h, cur_x, y, text[i], scale, r, g, b);
    cur_x += step;
  }
}

static void draw_char_micro_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, char ch, uint8_t r, uint8_t g, uint8_t b) {
  uint8_t c = (uint8_t)ch;
  if (c > 127) c = '?';
  const unsigned char* glyph = font3x5_basic[c];
  for (int row = 0; row < 5; ++row) {
    unsigned char byte = glyph[row];
    for (int col = 0; col < 3; ++col) {
      if ((byte >> (2 - col)) & 1) {
        set_pixel_rgb(p, orig_w, orig_h, x + col, y + row, r, g, b);
      }
    }
  }
}

static void draw_text_micro_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, const std::string& text, uint8_t r, uint8_t g, uint8_t b) {
  int cur_x = x;
  for (size_t i = 0; i < text.size(); ++i) {
    draw_char_micro_rgb(p, orig_w, orig_h, cur_x, y, text[i], r, g, b);
    cur_x += 4; // 3px glyph + 1px spacing
  }
}

static inline void parse_color_rgb(const std::string& hex, uint8_t& r, uint8_t& g, uint8_t& b) {
  if (hex.size() >= 7 && hex[0] == '#') {
    unsigned int rv = 0, gv = 0, bv = 0;
    if (std::sscanf(hex.c_str() + 1, "%02x%02x%02x", &rv, &gv, &bv) == 3) {
      r = (uint8_t)rv;
      g = (uint8_t)gv;
      b = (uint8_t)bv;
      return;
    }
  }
  // Default green #00CC66
  r = 0; g = 204; b = 102;
}

static void draw_line_rgb(unsigned char* p, int orig_w, int orig_h, int x0, int y0, int x1, int y1, int lwd, uint8_t r, uint8_t g, uint8_t b) {
  int dx = std::abs(x1 - x0), sx = x0 < x1 ? 1 : -1;
  int dy = -std::abs(y1 - y0), sy = y0 < y1 ? 1 : -1;
  int err = dx + dy, e2;

  while (true) {
    if (lwd <= 1) {
      set_pixel_rgb(p, orig_w, orig_h, x0, y0, r, g, b);
    } else {
      int half = lwd / 2;
      fill_rect_rgb(p, orig_w, orig_h, x0 - half, y0 - half, x0 + half, y0 + half, r, g, b);
    }
    if (x0 == x1 && y0 == y1) break;
    e2 = 2 * err;
    if (e2 >= dy) { err += dy; x0 += sx; }
    if (e2 <= dx) { err += dx; y0 += sy; }
  }
}

static void draw_circle_rgb(unsigned char* p, int orig_w, int orig_h, int cx, int cy, int radius, uint8_t r, uint8_t g, uint8_t b) {
  int r2 = radius * radius;
  for (int dy = -radius; dy <= radius; ++dy) {
    int y = cy + dy;
    if (y < 0 || y >= orig_h) continue;
    for (int dx = -radius; dx <= radius; ++dx) {
      int x = cx + dx;
      if (x < 0 || x >= orig_w) continue;
      if (dx * dx + dy * dy <= r2) {
        set_pixel_rgb(p, orig_w, orig_h, x, y, r, g, b);
      }
    }
  }
}

// ---------------------------------------------------------------------------
// MODERN PROPORTIONAL TYPOGRAPHY & HUD TELEMETRY
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Telemetry HUD and High-Resolution Typography (font8x16 + UTF-8 symbols)
// ---------------------------------------------------------------------------

static inline uint8_t decode_next_modern_char(const std::string& text, size_t& i) {
  uint8_t c = (uint8_t)text[i];
  if (c == 0xC2 && i + 1 < text.size()) {
    uint8_t c2 = (uint8_t)text[i + 1];
    if (c2 == 0xB1) { i++; return 0xF1; } // ± in CP437
    if (c2 == 0xB2) { i++; return 0xFD; } // ² in CP437
    if (c2 == 0xB0) { i++; return 0xF8; } // ° in CP437
  }
  return c;
}

static inline int get_char_width_modern(uint8_t c, double scale = 1.0) {
  if (c == ' ') return std::max(1, (int)std::round(5.0 * scale));
  if (c == ':' || c == '.' || c == ',' || c == '\'' || c == '!') return std::max(1, (int)std::round(4.0 * scale));
  if (c == '|' || c == '(' || c == ')' || c == '[' || c == ']') return std::max(1, (int)std::round(5.0 * scale));
  if (c == '1' || c == 'I' || c == 'i' || c == 'l') return std::max(1, (int)std::round(5.0 * scale));
  const unsigned char* glyph = font8x16_basic[c];
  int min_col = 7, max_col = 0;
  bool has_pixel = false;
  for (int row = 0; row < 16; ++row) {
    unsigned char byte = glyph[row];
    for (int col = 0; col < 8; ++col) {
      if ((byte >> (7 - col)) & 1) {
        has_pixel = true;
        if (col < min_col) min_col = col;
        if (col > max_col) max_col = col;
      }
    }
  }
  if (!has_pixel) return std::max(1, (int)std::round(5.0 * scale));
  return std::max(1, (int)std::round(std::max(4.0, (double)(max_col - min_col + 2)) * scale));
}

static inline int get_text_width_modern(const std::string& text, double scale = 1.0) {
  int w = 0;
  for (size_t i = 0; i < text.size(); ++i) {
    uint8_t c = decode_next_modern_char(text, i);
    w += get_char_width_modern(c, scale);
  }
  return w;
}

static int draw_char_modern_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, uint8_t c, double scale, uint8_t r, uint8_t g, uint8_t b, bool shadow = true) {
  if (c == ' ') {
    return std::max(1, (int)std::round(5.0 * scale));
  }
  const unsigned char* glyph = font8x16_basic[c];

  int min_col = 0, max_col = 7;
  bool found = false;
  for (int col = 0; col < 8; ++col) {
    for (int row = 0; row < 16; ++row) {
      if ((glyph[row] >> (7 - col)) & 1) {
        if (!found) { min_col = col; found = true; }
        max_col = col;
      }
    }
  }
  if (!found) return std::max(1, (int)std::round(5.0 * scale));
  int char_w = max_col - min_col + 1;

  // 1. Soft drop shadow (1px offset)
  if (shadow) {
    for (int row = 0; row < 16; ++row) {
      unsigned char byte = glyph[row];
      int sy0 = y + (int)std::floor(row * scale) + 1;
      int sy1 = y + (int)std::floor((row + 1) * scale);
      for (int col = min_col; col <= max_col; ++col) {
        if ((byte >> (7 - col)) & 1) {
          int sx0 = x + (int)std::floor((col - min_col) * scale) + 1;
          int sx1 = x + (int)std::floor((col - min_col + 1) * scale);
          fill_rect_alpha_rgb(p, orig_w, orig_h, sx0, sy0, sx1, sy1, 0, 0, 0, 0.65f);
        }
      }
    }
  }

  // 2. Crisp foreground glyph
  for (int row = 0; row < 16; ++row) {
    unsigned char byte = glyph[row];
    int py0 = y + (int)std::floor(row * scale);
    int py1 = y + (int)std::floor((row + 1) * scale) - 1;
    if (py1 < py0) py1 = py0;
    for (int col = min_col; col <= max_col; ++col) {
      if ((byte >> (7 - col)) & 1) {
        int px0 = x + (int)std::floor((col - min_col) * scale);
        int px1 = x + (int)std::floor((col - min_col + 1) * scale) - 1;
        if (px1 < px0) px1 = px0;
        fill_rect_rgb(p, orig_w, orig_h, px0, py0, px1, py1, r, g, b);
      }
    }
  }

  return std::max(1, (int)std::round((char_w + 1.0) * scale));
}

static void draw_text_modern_rgb(unsigned char* p, int orig_w, int orig_h, int x, int y, const std::string& text, double scale, uint8_t r, uint8_t g, uint8_t b, bool shadow = true) {
  int cur_x = x;
  for (size_t i = 0; i < text.size(); ++i) {
    uint8_t c = decode_next_modern_char(text, i);
    cur_x += draw_char_modern_rgb(p, orig_w, orig_h, cur_x, y, c, scale, r, g, b, shadow);
  }
}

struct HudTelemetryItem {
  std::string label;
  std::string value;
  uint8_t val_r, val_g, val_b;
};

static inline std::string trim_str(const std::string& s) {
  size_t start = s.find_first_not_of(" \t\r\n");
  if (start == std::string::npos) return "";
  size_t end = s.find_last_not_of(" \t\r\n");
  return s.substr(start, end - start + 1);
}

static void draw_hud_modern(
    unsigned char* p,
    int orig_w,
    int orig_h,
    const std::string& hud_text,
    const std::string& hud_pos,
    const std::string& hud_layout,
    double font_scale = 1.0,
    bool detailed_telemetry = false,
    Rcpp::Nullable<Rcpp::NumericVector> sparkline = R_NilValue
) {
  if (hud_text.empty() || font_scale <= 0.05) return;

  // 1. Split tokens by '|' or '\n'
  std::vector<HudTelemetryItem> items;
  std::string cur_tok = "";
  int bracket_depth = 0;
  for (size_t i = 0; i <= hud_text.size(); ++i) {
    char ch = (i < hud_text.size()) ? hud_text[i] : '\n';
    if (ch == '[') bracket_depth++;
    else if (ch == ']') bracket_depth = std::max(0, bracket_depth - 1);

    if (i == hud_text.size() || (bracket_depth == 0 && (ch == '|' || ch == '\n'))) {
      std::string t = trim_str(cur_tok);
      cur_tok = "";
      if (t.empty()) continue;

      HudTelemetryItem item;
      std::string t_lower = t;
      for (size_t k = 0; k < t_lower.size(); ++k) t_lower[k] = (char)::tolower(t_lower[k]);

      if (t_lower.rfind("frame", 0) == 0) {
        item.label = "FRAME";
        size_t sp = t.find(':');
        if (sp == std::string::npos) sp = t.find(' ');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 255; item.val_g = 255; item.val_b = 255; // Crisp White
      } else if (t_lower.find("fps") != std::string::npos || t_lower.rfind("speed", 0) == 0) {
        item.label = "SPEED";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 0; item.val_g = 255; item.val_b = 136; // Neon Emerald
      } else if (t_lower.rfind("latency", 0) == 0) {
        item.label = "LATENCY";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 0; item.val_g = 229; item.val_b = 255; // Electric Ice Blue
      } else if (t_lower.find("inf") != std::string::npos && t_lower.find("conf") == std::string::npos) {
        item.label = "  INF";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 150; item.val_g = 215; item.val_b = 255; // Soft Tech Sky
      } else if (t_lower.find("trk") != std::string::npos) {
        item.label = "  TRK";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 150; item.val_g = 215; item.val_b = 255;
      } else if (t_lower.find("gui") != std::string::npos) {
        item.label = "  GUI";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 150; item.val_g = 215; item.val_b = 255;
      } else if (t_lower.rfind("tracks", 0) == 0) {
        item.label = "TRACKS";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 255; item.val_g = 215; item.val_b = 0; // Bright Gold
      } else if (t_lower.rfind("conf", 0) == 0) {
        item.label = "CONF";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 100; item.val_g = 220; item.val_b = 255; // Crisp Cyan
      } else if (t_lower.rfind("flow", 0) == 0) {
        item.label = "FLOW";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 255; item.val_g = 140; item.val_b = 60; // Neon Coral / Orange
      } else if (t_lower.rfind("motion", 0) == 0) {
        item.label = "MOTION";
        size_t sp = t.find(':');
        item.value = (sp != std::string::npos) ? trim_str(t.substr(sp + 1)) : t;
        item.val_r = 120; item.val_g = 255; item.val_b = 120; // Electric Lime
      } else if (t_lower.find("in zone") != std::string::npos || t_lower.find("zone:") != std::string::npos) {
        item.label = "IN ZONE";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 255; item.val_g = 187; item.val_b = 0; // Glowing Amber
      } else if (t_lower.find("count") != std::string::npos) {
        item.label = "COUNTED";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 0; item.val_g = 229; item.val_b = 255; // Electric Cyan
      } else if (t_lower.rfind("size", 0) == 0) {
        item.label = "SIZE";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 210; item.val_g = 180; item.val_b = 255; // Soft Lavender
      } else if (t_lower.rfind("roi occ", 0) == 0) {
        item.label = "ROI OCC";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 255; item.val_g = 160; item.val_b = 120; // Warm Coral
      } else if (t_lower.rfind("mask cov", 0) == 0 || t_lower.rfind("cov", 0) == 0) {
        item.label = (t_lower.rfind("mask cov", 0) == 0) ? "MASK COV" : "COV";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 255; item.val_g = 160; item.val_b = 120; // Warm Coral
      } else if (t_lower.rfind("area", 0) == 0) {
        item.label = "AREA";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 210; item.val_g = 180; item.val_b = 255; // Soft Lavender
      } else if (t_lower.rfind("perim", 0) == 0) {
        item.label = "PERIM";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 100; item.val_g = 240; item.val_b = 200; // Mint Aqua
      } else if (t_lower.rfind("dims", 0) == 0) {
        item.label = "DIMS";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 255; item.val_g = 215; item.val_b = 110; // Warm Gold
      } else if (t_lower.rfind("circ", 0) == 0) {
        item.label = "CIRC";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 245; item.val_g = 165; item.val_b = 225; // Orchid Pink
      } else if (t_lower.rfind("shape", 0) == 0) {
        item.label = "SHAPE";
        size_t cp = t.find(':');
        item.value = (cp != std::string::npos) ? trim_str(t.substr(cp + 1)) : t;
        item.val_r = 175; item.val_g = 200; item.val_b = 255; // Sky Violet
      } else if (t_lower.find(" seg") != std::string::npos || t_lower.rfind("segments", 0) == 0) {
        item.label = "SEGMENTS";
        size_t cp = t.find(':');
        if (cp != std::string::npos) {
          item.value = trim_str(t.substr(cp + 1));
        } else {
          size_t sp = t_lower.find(" seg");
          item.value = (sp != std::string::npos) ? trim_str(t.substr(0, sp)) : t;
        }
        item.val_r = 100; item.val_g = 240; item.val_b = 200; // Mint Aqua
      } else if (t_lower.find("det") != std::string::npos || t_lower.rfind("objects", 0) == 0) {
        item.label = "OBJECTS";
        size_t dp = t.find(':');
        if (dp == std::string::npos) dp = t.find(" Det");
        if (dp == std::string::npos) dp = t.find(" det");
        item.value = (dp != std::string::npos) ? trim_str(t.substr(dp + 1)) : t;
        item.val_r = 255; item.val_g = 255; item.val_b = 255;
      } else if (t.find(':') != std::string::npos) {
        size_t cp = t.find(':');
        item.label = trim_str(t.substr(0, cp));
        item.value = trim_str(t.substr(cp + 1));
        item.val_r = 255; item.val_g = 255; item.val_b = 255;
      } else {
        item.label = t;
        item.value = "";
        item.val_r = 255; item.val_g = 255; item.val_b = 255;
      }
      items.push_back(item);
    } else {
      cur_tok += ch;
    }
  }

  if (items.empty()) return;

  int margin = 14;
  double scale = std::max(0.4, font_scale);
  auto S = [&scale](double v) -> int { return std::max(1, (int)std::round(v * scale)); };

  int card_w = 0, card_h = 0;
  bool is_vertical = (hud_layout != "horizontal" && hud_layout != "horiz");
  bool has_spark = detailed_telemetry && sparkline.isNotNull();

  if (is_vertical) {
    auto compute_vert_dims = [&](double sc) {
      auto Sc = [sc](double v) -> int { return std::max(1, (int)std::round(v * sc)); };
      int max_label_w = 0, max_val_w = 0;
      int num_dividers = 0;
      for (size_t k = 0; k < items.size(); ++k) {
        int lw = get_text_width_modern(items[k].label, sc);
        int vw = get_text_width_modern(items[k].value, sc);
        if (lw > max_label_w) max_label_w = lw;
        if (vw > max_val_w) max_val_w = vw;
        if (detailed_telemetry) {
          if (items[k].label.find("GUI") != std::string::npos ||
              (items[k].label == "LATENCY" && (k + 1 >= items.size() || items[k + 1].label.find("INF") == std::string::npos)) ||
              items[k].label == "MOTION" ||
              items[k].label == "COUNTED" ||
              items[k].label == "ROI OCC" ||
              items[k].label == "MASK COV") {
            num_dividers++;
          }
        }
      }
      int cw = std::max(Sc(140), max_label_w + max_val_w + Sc(24));
      if (detailed_telemetry) {
        cw = std::max(cw, Sc(260));
      }
      int spark_extra = has_spark ? Sc(130) : 0;
      int ch = Sc(28 + (int)items.size() * 19 + num_dividers * 6 + 10) + spark_extra;
      card_w = cw;
      card_h = ch;
    };
    compute_vert_dims(scale);
    if (orig_h > 2 * margin + 60 && card_h > orig_h - 2 * margin) {
      scale = std::max(0.35, scale * (double)(orig_h - 2 * margin) / (double)card_h);
      compute_vert_dims(scale);
    }
  } else {
    // Horizontal layout
    int content_w = S(26); // dot + padding
    for (size_t k = 0; k < items.size(); ++k) {
      int lw = get_text_width_modern(items[k].label + ":", scale);
      int vw = get_text_width_modern(items[k].value, scale);
      content_w += lw + S(4) + vw + S(14);
    }
    card_w = content_w;
    card_h = S(28);
  }

  // 2. Position calculation
  std::string pos_str = hud_pos;
  for (size_t k = 0; k < pos_str.size(); ++k) pos_str[k] = (char)::tolower(pos_str[k]);

  int x1 = 0, y1 = 0, x2 = 0, y2 = 0;
  double custom_x = 0.0, custom_y = 0.0;
  if (sscanf(pos_str.c_str(), "%lf,%lf", &custom_x, &custom_y) == 2 ||
      sscanf(pos_str.c_str(), "%lf_%lf", &custom_x, &custom_y) == 2 ||
      sscanf(pos_str.c_str(), "%lf %lf", &custom_x, &custom_y) == 2) {
    int target_x = (custom_x <= 1.0) ? (int)std::round(custom_x * orig_w) : (int)std::round(custom_x);
    int target_y = (custom_y <= 1.0) ? (int)std::round(custom_y * orig_h) : (int)std::round(custom_y);
    x1 = target_x;
    y1 = target_y;
    x2 = x1 + card_w;
    y2 = y1 + card_h;
    if (x2 > orig_w - margin) {
      x2 = orig_w - margin;
      x1 = x2 - card_w;
    }
    if (x1 < margin) {
      x1 = margin;
      x2 = x1 + card_w;
    }
    if (y2 > orig_h - margin) {
      y2 = orig_h - margin;
      y1 = y2 - card_h;
    }
    if (y1 < margin) {
      y1 = margin;
      y2 = y1 + card_h;
    }
  } else if (pos_str == "top-left" || pos_str == "topleft") {
    x1 = margin;
    y1 = margin;
    x2 = x1 + card_w;
    y2 = y1 + card_h;
  } else if (pos_str == "bottom-right" || pos_str == "bottomright") {
    x2 = orig_w - margin;
    x1 = x2 - card_w;
    y2 = orig_h - margin;
    y1 = y2 - card_h;
  } else if (pos_str == "bottom-left" || pos_str == "bottomleft") {
    x1 = margin;
    x2 = x1 + card_w;
    y2 = orig_h - margin;
    y1 = y2 - card_h;
  } else if (pos_str == "top") {
    x1 = (orig_w - card_w) / 2;
    x2 = x1 + card_w;
    y1 = margin;
    y2 = y1 + card_h;
  } else if (pos_str == "bottom") {
    x1 = (orig_w - card_w) / 2;
    x2 = x1 + card_w;
    y2 = orig_h - margin;
    y1 = y2 - card_h;
  } else {
    // Default to "top-right"
    x2 = orig_w - margin;
    x1 = x2 - card_w;
    y1 = margin;
    y2 = y1 + card_h;
  }

  // Clamp within image bounds
  x1 = std::max(0, x1); y1 = std::max(0, y1);
  x2 = std::min(orig_w - 1, x2); y2 = std::min(orig_h - 1, y2);

  // 3. Render Card Backdrop
  // Dark Obsidian Slate with 82% alpha
  fill_rect_alpha_rgb(p, orig_w, orig_h, x1, y1, x2, y2, 12, 18, 28, 0.82f);
  // 1px subtle tech border
  draw_box_rgb(p, orig_w, orig_h, x1, y1, x2, y2, 1, 35, 60, 85);
  // Glowing cyan top accent line
  fill_rect_rgb(p, orig_w, orig_h, x1, y1, x2, y1 + std::max(2, S(2)), 0, 229, 255);

  // 4. Render Content
  if (is_vertical) {
    // Header with glowing status dot
    draw_circle_rgb(p, orig_w, orig_h, x1 + S(10), y1 + S(13), std::max(2, S(2)), 0, 255, 136);
    draw_text_modern_rgb(p, orig_w, orig_h, x1 + S(17), y1 + S(6), "TELEMETRY", scale, 0, 229, 255);
    if (detailed_telemetry) {
      int dw = get_text_width_modern("DIAGNOSTIC", scale);
      draw_text_modern_rgb(p, orig_w, orig_h, x2 - S(12) - dw, y1 + S(6), "DIAGNOSTIC", scale, 148, 176, 196);
    }
    // Subtle horizontal divider line below header
    draw_line_rgb(p, orig_w, orig_h, x1 + S(8), y1 + S(24), x2 - S(8), y1 + S(24), 1, 35, 55, 78);

    // Rows
    int cur_y = y1 + S(28);
    for (size_t k = 0; k < items.size(); ++k) {
      // Label in cool slate
      draw_text_modern_rgb(p, orig_w, orig_h, x1 + S(10), cur_y, items[k].label, scale, 148, 176, 196);
      // Value right-aligned in its high-contrast color
      if (!items[k].value.empty()) {
        int vw = get_text_width_modern(items[k].value, scale);
        draw_text_modern_rgb(p, orig_w, orig_h, x2 - S(10) - vw, cur_y, items[k].value, scale, items[k].val_r, items[k].val_g, items[k].val_b);
      }
      cur_y += S(19);

      // Section divider line in detailed telemetry mode
      if (detailed_telemetry && k + 1 < items.size()) {
        if (items[k].label.find("GUI") != std::string::npos ||
            (items[k].label == "LATENCY" && items[k + 1].label.find("INF") == std::string::npos) ||
            items[k].label == "MOTION" ||
            items[k].label == "COUNTED" ||
            items[k].label == "ROI OCC" ||
            items[k].label == "MASK COV") {
          draw_line_rgb(p, orig_w, orig_h, x1 + S(8), cur_y - S(2), x2 - S(8), cur_y - S(2), 1, 35, 55, 78);
          cur_y += S(6);
        }
      }
    }

    // Sparkline at the bottom
    if (has_spark) {
      Rcpp::NumericVector sp_vec(sparkline.get());
      if (sp_vec.size() >= 5) {
        int sp_x = x1 + S(10);
        int sp_w = card_w - S(20);
        int sp_h = S(108);
        int sp_y = y2 - S(8) - sp_h;

        // Label above sparkline
        draw_text_modern_rgb(p, orig_w, orig_h, sp_x, sp_y - S(12), "FLOW TREND (20F)", scale, 120, 150, 180, false);

        // Recessed track
        fill_rect_alpha_rgb(p, orig_w, orig_h, sp_x, sp_y, sp_x + sp_w, sp_y + sp_h, 15, 22, 35, 0.90f);
        draw_box_rgb(p, orig_w, orig_h, sp_x, sp_y, sp_x + sp_w, sp_y + sp_h, 1, 35, 55, 80);

        // Subtle tech grid lines (25%, 50%, 75% height)
        draw_line_rgb(p, orig_w, orig_h, sp_x + S(2), sp_y + sp_h / 4, sp_x + sp_w - S(2), sp_y + sp_h / 4, 1, 22, 34, 50);
        draw_line_rgb(p, orig_w, orig_h, sp_x + S(2), sp_y + sp_h / 2, sp_x + sp_w - S(2), sp_y + sp_h / 2, 1, 28, 42, 62);
        draw_line_rgb(p, orig_w, orig_h, sp_x + S(2), sp_y + (3 * sp_h) / 4, sp_x + sp_w - S(2), sp_y + (3 * sp_h) / 4, 1, 22, 34, 50);

        int n_pts = std::min(20, (int)sp_vec.size());
        double max_v = 1.0;
        for (int k = 0; k < n_pts; ++k) {
          if (sp_vec[k] > max_v) max_v = sp_vec[k];
        }

        int step_px = (sp_w - S(4)) / n_pts;
        int bar_w = std::max(2, step_px - 1);
        for (int k = 0; k < n_pts; ++k) {
          double norm = std::max(0.0, std::min(1.0, sp_vec[k] / max_v));
          int bh = std::max((sp_vec[k] > 0.001 ? 2 : 0), (int)std::round(norm * (sp_h - S(4))));
          int bx = sp_x + S(2) + k * step_px;
          int by2_b = sp_y + sp_h - S(2);
          int by1_b = by2_b - bh;
          uint8_t br = 0, bg = 229, bb = 255;
          if (k == n_pts - 1) {
            br = 255; bg = 220; bb = 60; // highlight current frame
          } else if (norm > 0.6) {
            br = 0; bg = 255; bb = 136; // green peak
          }
          fill_rect_rgb(p, orig_w, orig_h, bx, by1_b, bx + bar_w, by2_b, br, bg, bb);
        }
      }
    }
  } else {
    // Horizontal layout
    draw_circle_rgb(p, orig_w, orig_h, x1 + S(10), y1 + S(14), std::max(2, S(2)), 0, 255, 136);
    int cur_x = x1 + S(18);
    for (size_t k = 0; k < items.size(); ++k) {
      if (k > 0) {
        draw_line_rgb(p, orig_w, orig_h, cur_x - S(6), y1 + S(5), cur_x - S(6), y2 - S(5), 1, 40, 65, 90);
      }
      std::string lbl_str = items[k].label + ":";
      draw_text_modern_rgb(p, orig_w, orig_h, cur_x, y1 + S(6), lbl_str, scale, 148, 176, 196);
      cur_x += get_text_width_modern(lbl_str, scale) + S(4);
      draw_text_modern_rgb(p, orig_w, orig_h, cur_x, y1 + S(6), items[k].value, scale, items[k].val_r, items[k].val_g, items[k].val_b);
      cur_x += get_text_width_modern(items[k].value, scale) + S(12);
    }
  }
}



// 16 COCO anatomical skeleton pairs (0-indexed)
// 0: nose, 1: left_eye, 2: right_eye, 3: left_ear, 4: right_ear,
// 5: left_shoulder, 6: right_shoulder, 7: left_elbow, 8: right_elbow,
// 9: left_wrist, 10: right_wrist, 11: left_hip, 12: right_hip,
// 13: left_knee, 14: right_knee, 15: left_ankle, 16: right_ankle
static const int SKELETON_PAIRS[16][2] = {
  {0, 1}, {0, 2}, {1, 3}, {2, 4},     // 0..3: facial (red)
  {5, 6}, {5, 11}, {6, 12}, {11, 12}, // 4..7: torso (orange)
  {5, 7}, {7, 9},                     // 8..9: left arm (green)
  {6, 8}, {8, 10},                    // 10..11: right arm (blue)
  {11, 13}, {13, 15},                 // 12..13: left leg (purple)
  {12, 14}, {14, 16}                  // 14..15: right leg (magenta)
};

static const uint8_t LIMB_COLORS[16][3] = {
  {255, 75, 75},   {255, 75, 75},   {255, 75, 75},   {255, 75, 75},   // facial (red)
  {255, 165, 0},   {255, 165, 0},   {255, 165, 0},   {255, 165, 0},   // torso (orange)
  {0, 204, 102},   {0, 204, 102},                                     // left arm (green)
  {0, 153, 255},   {0, 153, 255},                                     // right arm (blue)
  {153, 51, 255},  {153, 51, 255},                                    // left leg (purple)
  {255, 0, 255},   {255, 0, 255}                                      // right leg (magenta)
};

static bool clip_line_to_rect(double& x0, double& y0, double& x1, double& y1, double rx1, double ry1, double rx2, double ry2) {
  double dx = x1 - x0;
  double dy = y1 - y0;
  double p[4] = {-dx, dx, -dy, dy};
  double q[4] = {x0 - rx1, rx2 - x0, y0 - ry1, ry2 - y0};
  double u1 = 0.0, u2 = 1.0;

  for (int i = 0; i < 4; ++i) {
    if (p[i] == 0.0) {
      if (q[i] < 0.0) return false;
    } else {
      double t = q[i] / p[i];
      if (p[i] < 0.0) {
        if (t > u2) return false;
        if (t > u1) u1 = t;
      } else {
        if (t < u1) return false;
        if (t < u2) u2 = t;
      }
    }
  }

  if (u1 > u2) return false;

  double nx0 = x0 + u1 * dx;
  double ny0 = y0 + u1 * dy;
  double nx1 = x0 + u2 * dx;
  double ny1 = y0 + u2 * dy;

  x0 = nx0;
  y0 = ny0;
  x1 = nx1;
  y1 = ny1;
  return true;
}

// [[Rcpp::export]]
bool draw_yolo_detections_bgr_cpp(
    Rcpp::RawVector bm,
    Rcpp::NumericVector xmin,
    Rcpp::NumericVector ymin,
    Rcpp::NumericVector xmax,
    Rcpp::NumericVector ymax,
    Rcpp::CharacterVector labels,
    Rcpp::NumericVector scores,
    Rcpp::CharacterVector colors,
    int lwd = 2,
    std::string hud_text = "",
    double font_scale = 1.0,
    Rcpp::Nullable<Rcpp::NumericMatrix> keypoints = R_NilValue,
    double kpt_threshold = 0.3,
    int kpt_radius = 4,
    bool draw_skeleton = true,
    bool draw_boxes = true,
    Rcpp::Nullable<Rcpp::IntegerVector> track_ids = R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> flash = R_NilValue,
    Rcpp::Nullable<Rcpp::List> history_x = R_NilValue,
    Rcpp::Nullable<Rcpp::List> history_y = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> roi = R_NilValue,
    std::string roi_label = "",
    double roi_alpha = 0.3,
    Rcpp::Nullable<Rcpp::NumericVector> count_line = R_NilValue,
    std::string count_line_label = "",
    Rcpp::Nullable<Rcpp::LogicalVector> counted = R_NilValue,
    bool hide_outside_roi = true,
    bool hide_counted = true,
    bool flash_counted = true,
    bool show_text = true,
    bool show_conf = true,
    bool show_class = true,
    bool show_id = false,
    bool badge = true,
    double pad_scale = 1.0,
    Rcpp::Nullable<Rcpp::IntegerMatrix> mask_labels = R_NilValue,
    double mask_alpha = 0.4,
    int mask_offset_x = 0,
    int mask_offset_y = 0,
    bool draw_masks = true,
    Rcpp::Nullable<Rcpp::IntegerVector> mask_ids = R_NilValue,
    std::string hud_pos = "top-right",
    std::string hud_layout = "vertical",
    double font_scale_hud = -1.0,
    double font_scale_roi = 1,
    bool detailed_telemetry = false,
    Rcpp::Nullable<Rcpp::NumericVector> sparkline = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> mask_shift_x = R_NilValue,
    Rcpp::Nullable<Rcpp::NumericVector> mask_shift_y = R_NilValue,
    bool show_point = false,
    int point_radius = 4,
    std::string point_col = ""
) {
  SEXP dim_attr = Rf_getAttrib(bm, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return false;
  int* dims = INTEGER(dim_attr);
  int orig_w = dims[1];
  int orig_h = dims[2];
  unsigned char* p = RAW(bm);

  // 1. Draw ROI box if specified
  bool has_roi_bounds = false;
  int rx1 = 0, ry1 = 0, rx2 = 0, ry2 = 0;
  if (roi.isNotNull()) {
    Rcpp::NumericVector rbox(roi.get());
    if (rbox.size() >= 4) {
      has_roi_bounds = true;
      rx1 = (int)std::round(rbox[0]);
      ry1 = (int)std::round(rbox[1]);
      rx2 = (int)std::round(rbox[2]);
      ry2 = (int)std::round(rbox[3]);
      if (rx1 > rx2) std::swap(rx1, rx2);
      if (ry1 > ry2) std::swap(ry1, ry2);

      // Semi-transparent salmon fill if roi_alpha > 0 (RGB: 250, 128, 114)
      if (roi_alpha > 0.001) {
        fill_rect_alpha_rgb(p, orig_w, orig_h, rx1, ry1, rx2, ry2, 250, 128, 114, (float)roi_alpha);
      }
      draw_box_rgb(p, orig_w, orig_h, rx1, ry1, rx2, ry2, 1, 250, 128, 114);

      std::string rlabel = !roi_label.empty() ? roi_label : "ROI / MONITORED ZONE";
      int rw = (int)std::round((double)rlabel.size() * 8.0 * font_scale_roi);
      int rh = std::max(12, (int)std::round(16.0 * font_scale_roi));
      int r_pad = std::max(2, (int)std::round(4.0 * font_scale_roi));
      int r_y = std::max(0, ry1 - rh);
      int text_y_off = std::max(0, (rh - (int)std::round(8.0 * font_scale_roi)) / 2);

      if (ry1 < rh) {
        fill_rect_rgb(p, orig_w, orig_h, rx1, ry1, rx1 + rw + 2 * r_pad, ry1 + rh, 25, 25, 25);
        draw_box_rgb(p, orig_w, orig_h, rx1, ry1, rx1 + rw + 2 * r_pad, ry1 + rh, 1, 250, 128, 114);
        draw_text_rgb(p, orig_w, orig_h, rx1 + r_pad, ry1 + text_y_off, rlabel, font_scale_roi, 250, 128, 114);
      } else {
        fill_rect_rgb(p, orig_w, orig_h, rx1, r_y, rx1 + rw + 2 * r_pad, ry1, 25, 25, 25);
        draw_box_rgb(p, orig_w, orig_h, rx1, r_y, rx1 + rw + 2 * r_pad, ry1, 1, 250, 128, 114);
        draw_text_rgb(p, orig_w, orig_h, rx1 + r_pad, r_y + text_y_off, rlabel, font_scale_roi, 250, 128, 114);
      }
    }
  }

  // 2. Draw virtual counting line if specified
  if (count_line.isNotNull()) {
    Rcpp::NumericVector cline(count_line.get());
    if (cline.size() >= 4) {
      int lx1 = (int)std::round(cline[0]);
      int ly1 = (int)std::round(cline[1]);
      int lx2 = (int)std::round(cline[2]);
      int ly2 = (int)std::round(cline[3]);
      draw_line_rgb(p, orig_w, orig_h, lx1, ly1, lx2, ly2, 3, 0, 229, 255);
      draw_circle_rgb(p, orig_w, orig_h, lx1, ly1, 5, 0, 229, 255);
      draw_circle_rgb(p, orig_w, orig_h, lx2, ly2, 5, 0, 229, 255);

      if (!count_line_label.empty()) {
        std::string clabel = count_line_label;
        int lw = (int)clabel.size() * 8;

        // Position label at the border/extremity instead of the center
        int tag_x1 = 0, tag_y1 = 0, tag_x2 = 0, tag_y2 = 0;
        bool is_vertical = std::abs(ly2 - ly1) >= std::abs(lx2 - lx1);

        if (is_vertical) {
          int top_y = std::min(ly1, ly2);
          tag_y1 = (top_y < 18) ? 0 : (top_y - 18);
          tag_y2 = tag_y1 + 16;
          int lx = (ly1 <= ly2) ? lx1 : lx2;
          if (lx - lw - 8 >= 0) {
            tag_x2 = lx;
            tag_x1 = tag_x2 - lw - 8;
          } else {
            tag_x1 = lx;
            tag_x2 = std::min(orig_w - 1, tag_x1 + lw + 8);
          }
        } else {
          int left_x = std::min(lx1, lx2);
          tag_x1 = std::max(0, left_x);
          tag_x2 = std::min(orig_w - 1, tag_x1 + lw + 8);
          int ly = (lx1 <= lx2) ? ly1 : ly2;
          tag_y1 = (ly < 18) ? ly : (ly - 18);
          tag_y2 = tag_y1 + 16;
        }

        fill_rect_rgb(p, orig_w, orig_h, tag_x1, tag_y1, tag_x2, tag_y2, 25, 25, 25);
        draw_box_rgb(p, orig_w, orig_h, tag_x1, tag_y1, tag_x2, tag_y2, 1, 0, 229, 255);
        draw_text_rgb(p, orig_w, orig_h, tag_x1 + 4, tag_y1 + 4, clabel, 1, 0, 229, 255);
      }
    }
  }

  int n_dets = xmin.size();

  bool has_kpts_input = false;
  Rcpp::NumericMatrix kpt_mat;
  if (keypoints.isNotNull()) {
    kpt_mat = Rcpp::as<Rcpp::NumericMatrix>(keypoints);
    if (kpt_mat.nrow() == n_dets && kpt_mat.ncol() >= 51) {
      has_kpts_input = true;
    }
  }

  bool has_tracks = track_ids.isNotNull();
  Rcpp::IntegerVector t_ids;
  if (has_tracks) t_ids = Rcpp::as<Rcpp::IntegerVector>(track_ids);

  bool has_flash = flash.isNotNull();
  Rcpp::IntegerVector flash_vec;
  if (has_flash) flash_vec = Rcpp::as<Rcpp::IntegerVector>(flash);

  bool has_history = (history_x.isNotNull() && history_y.isNotNull());
  Rcpp::List hx_list, hy_list;
  if (has_history) {
    hx_list = Rcpp::as<Rcpp::List>(history_x);
    hy_list = Rcpp::as<Rcpp::List>(history_y);
  }

  bool has_counted = counted.isNotNull();
  Rcpp::LogicalVector counted_vec;
  if (has_counted) counted_vec = Rcpp::as<Rcpp::LogicalVector>(counted);

  bool has_masks_input = draw_masks && mask_labels.isNotNull();
  Rcpp::IntegerMatrix ml;
  const int* m_ptr = NULL;
  int mw = 0, mh = 0;
  int alpha_val = (int)std::round(std::max(0.0, std::min(1.0, mask_alpha)) * 256.0);
  int inv_alpha = 256 - alpha_val;
  if (has_masks_input) {
    ml = Rcpp::as<Rcpp::IntegerMatrix>(mask_labels);
    mw = ml.nrow();
    mh = ml.ncol();
    m_ptr = INTEGER(ml);
  }

  bool has_mids = mask_ids.isNotNull();
  Rcpp::IntegerVector mids_vec;
  if (has_mids) mids_vec = Rcpp::as<Rcpp::IntegerVector>(mask_ids);

  bool has_shifts = (mask_shift_x.isNotNull() && mask_shift_y.isNotNull());
  Rcpp::NumericVector shift_x_vec, shift_y_vec;
  if (has_shifts) {
    shift_x_vec = Rcpp::as<Rcpp::NumericVector>(mask_shift_x);
    shift_y_vec = Rcpp::as<Rcpp::NumericVector>(mask_shift_y);
  }

  // Draw semi-transparent filled instance segmentation masks (no contours)
  if (has_masks_input && alpha_val > 0 && m_ptr != NULL) {
    for (int i = 0; i < n_dets; ++i) {
      int target_lbl = (has_mids && i < mids_vec.size()) ? mids_vec[i] : (i + 1);
      if (target_lbl <= 0) continue;

      int x1 = (int)std::round(xmin[i]);
      int y1 = (int)std::round(ymin[i]);
      int x2 = (int)std::round(xmax[i]);
      int y2 = (int)std::round(ymax[i]);

      if (hide_outside_roi && has_roi_bounds) {
        int cx = (x1 + x2) / 2;
        int cy = (y1 + y2) / 2;
        if (cx < rx1 || cx > rx2 || cy < ry1 || cy > ry2) continue;
      }
      if (hide_counted && has_counted && i < counted_vec.size() && counted_vec[i]) {
        int cur_flash = (has_flash && i < flash_vec.size()) ? flash_vec[i] : 0;
        if (!flash_counted || cur_flash <= 0) continue;
      }

      uint8_t mr = 0, mg = 204, mb = 102;
      if (colors.size() > 0) {
        std::string c_str = Rcpp::as<std::string>(colors[i % colors.size()]);
        parse_color_rgb(c_str, mr, mg, mb);
      }

      int isx = (has_shifts && i < shift_x_vec.size()) ? (int)std::round(shift_x_vec[i]) : 0;
      int isy = (has_shifts && i < shift_y_vec.size()) ? (int)std::round(shift_y_vec[i]) : 0;

      int bx1 = std::max(0, std::min(orig_w - 1, x1));
      int bx2 = std::max(0, std::min(orig_w - 1, x2));
      int by1 = std::max(0, std::min(orig_h - 1, y1));
      int by2 = std::max(0, std::min(orig_h - 1, y2));

      #pragma omp parallel for schedule(static) if(by2 - by1 > 32)
      for (int y = by1; y <= by2; ++y) {
        int my = y - mask_offset_y - isy;
        if (my < 0 || my >= mh) continue;
        size_t row_start = (size_t)y * ((size_t)3 * orig_w);
        size_t m_col_start = (size_t)my * mw;

        for (int x = bx1; x <= bx2; ++x) {
          int mx = x - mask_offset_x - isx;
          if (mx < 0 || mx >= mw) continue;

          if (m_ptr[m_col_start + mx] == target_lbl) {
            size_t idx = (size_t)x * 3 + row_start;
            p[idx]     = (uint8_t)(((int)p[idx]     * inv_alpha + (int)mr * alpha_val) >> 8);
            p[idx + 1] = (uint8_t)(((int)p[idx + 1] * inv_alpha + (int)mg * alpha_val) >> 8);
            p[idx + 2] = (uint8_t)(((int)p[idx + 2] * inv_alpha + (int)mb * alpha_val) >> 8);
          }
        }
      }
    }
  }

  for (int i = 0; i < n_dets; ++i) {
    int x1 = (int)std::round(xmin[i]);
    int y1 = (int)std::round(ymin[i]);
    int x2 = (int)std::round(xmax[i]);
    int y2 = (int)std::round(ymax[i]);

    // 1. Suppress if outside ROI
    if (hide_outside_roi && has_roi_bounds) {
      int cx = (x1 + x2) / 2;
      int cy = (y1 + y2) / 2;
      if (cx < rx1 || cx > rx2 || cy < ry1 || cy > ry2) {
        continue;
      }
    }

    // 2. Suppress if already crossed virtual counting line
    int cur_flash = (has_flash && i < flash_vec.size()) ? flash_vec[i] : 0;
    if (hide_counted && has_counted && i < counted_vec.size() && counted_vec[i]) {
      if (!flash_counted || cur_flash <= 0) {
        continue;
      }
    }

    uint8_t r = 0, g = 204, b = 102;
    if (colors.size() > 0) {
      std::string c_str = Rcpp::as<std::string>(colors[i % colors.size()]);
      parse_color_rgb(c_str, r, g, b);
    }

    // Flash bright neon green if just crossed counting line
    int cur_lwd = lwd;
    if (has_flash && i < flash_vec.size() && flash_vec[i] > 0) {
      r = 0; g = 255; b = 128;
      cur_lwd = lwd + 1;
    }

    // Draw motion trail behind object
    if (has_history && i < hx_list.size() && i < hy_list.size()) {
      Rcpp::NumericVector hx = hx_list[i];
      Rcpp::NumericVector hy = hy_list[i];
      int h_len = hx.size();
      for (int h = 0; h < h_len - 1; ++h) {
        double px0 = hx[h];
        double py0 = hy[h];
        double px1 = hx[h + 1];
        double py1 = hy[h + 1];
        if (hide_outside_roi && has_roi_bounds) {
          if (!clip_line_to_rect(px0, py0, px1, py1, rx1, ry1, rx2, ry2)) continue;
        }
        draw_line_rgb(p, orig_w, orig_h, (int)std::round(px0), (int)std::round(py0), (int)std::round(px1), (int)std::round(py1), std::max(1, lwd - 1), r, g, b);
      }
      if (h_len > 0) {
        int cx = (int)std::round(hx[h_len - 1]);
        int cy = (int)std::round(hy[h_len - 1]);
        bool draw_dot = true;
        if (hide_outside_roi && has_roi_bounds) {
          if (cx < rx1 || cx > rx2 || cy < ry1 || cy > ry2) draw_dot = false;
        }
        if (draw_dot) {
          draw_circle_rgb(p, orig_w, orig_h, cx, cy, 3, r, g, b);
        }
      }
    }

    int cx = (x1 + x2) / 2;
    int cy = (y1 + y2) / 2;

    if (show_point) {
      uint8_t pr = r, pg = g, pb = b;
      if (!point_col.empty()) {
        parse_color_rgb(point_col, pr, pg, pb);
      }
      draw_circle_rgb(p, orig_w, orig_h, cx, cy, std::max(1, point_radius), pr, pg, pb);
    }

    if (draw_boxes) {
      // 1. Draw bounding box border
      draw_box_rgb(p, orig_w, orig_h, x1, y1, x2, y2, cur_lwd, r, g, b);
    }

    if (draw_boxes || show_point) {
      bool draw_label = show_text && (font_scale > 0.05);
      bool use_micro = (font_scale < 0.75);

      // 2. Format label string
      std::string lbl = "";
      if (draw_label) {
        if (show_id && has_tracks && i < t_ids.size()) {
          lbl += "#" + std::to_string(t_ids[i]);
        }
        if (show_class && i < labels.size()) {
          std::string cl = Rcpp::as<std::string>(labels[i]);
          if (!cl.empty()) {
            if (!lbl.empty()) lbl += " ";
            lbl += cl;
          }
        }
        if (show_conf && i < scores.size() && !NumericVector::is_na(scores[i])) {
          char buf[32];
          std::snprintf(buf, sizeof(buf), " %.2f", scores[i]);
          lbl += buf;
        }
      }

      if (!lbl.empty()) {
        int char_w = use_micro ? 4 : std::max(1, (int)std::round(8.0 * font_scale));
        int char_h = use_micro ? 5 : std::max(1, (int)std::round(8.0 * font_scale));
        int base_pad = use_micro ? 1 : std::max(1, (int)std::round(2.0 * font_scale));
        int tag_pad = (int)std::round(base_pad * std::max(0.0, pad_scale));
        int text_w = (int)lbl.size() * char_w;
        int text_h = char_h;
        int tag_w = text_w + 2 * tag_pad;
        int tag_h = text_h + 2 * tag_pad;

        int tag_y1, tag_y2, tag_x1, tag_x2;
        if (draw_boxes) {
          tag_y1 = y1 - tag_h;
          tag_y2 = y1;
          if (tag_y1 < 0) {
            tag_y1 = y1;
            tag_y2 = y1 + tag_h;
          }
          tag_x1 = x1;
          tag_x2 = x1 + tag_w;
        } else {
          tag_y1 = cy - point_radius - tag_h - 2;
          tag_y2 = tag_y1 + tag_h;
          if (tag_y1 < 0) {
            tag_y1 = cy + point_radius + 2;
            tag_y2 = tag_y1 + tag_h;
          }
          tag_x1 = cx - tag_w / 2;
          tag_x2 = tag_x1 + tag_w;
        }
        if (tag_x2 >= orig_w) {
          tag_x2 = orig_w - 1;
          tag_x1 = std::max(0, tag_x2 - tag_w);
        }
        if (tag_x1 < 0) {
          tag_x1 = 0;
          tag_x2 = std::min(orig_w - 1, tag_w);
        }

        // Draw tag background if badge == true
        if (badge) {
          fill_rect_rgb(p, orig_w, orig_h, tag_x1, tag_y1, tag_x2, tag_y2, r, g, b);
        }

        // Contrast text color (white/black on solid badge, or box border color if no badge)
        uint8_t tr = r, tg = g, tb = b;
        if (badge) {
          tr = 255; tg = 255; tb = 255;
          double luma = 0.299 * r + 0.587 * g + 0.114 * b;
          if (luma > 180.0) {
            tr = 0; tg = 0; tb = 0;
          }
        }

        // Draw text
        if (use_micro) {
          draw_text_micro_rgb(p, orig_w, orig_h, tag_x1 + tag_pad, tag_y1 + tag_pad, lbl, tr, tg, tb);
        } else {
          draw_text_rgb(p, orig_w, orig_h, tag_x1 + tag_pad, tag_y1 + tag_pad, lbl, font_scale, tr, tg, tb);
        }
      }
    }

    // 3. Draw pose keypoints & skeleton limbs if present
    if (has_kpts_input && draw_skeleton) {
      int limb_lwd = std::max(1, lwd);
      // a) Draw skeleton limbs
      for (int pair_idx = 0; pair_idx < 16; ++pair_idx) {
        int p1 = SKELETON_PAIRS[pair_idx][0];
        int p2 = SKELETON_PAIRS[pair_idx][1];
        double conf1 = kpt_mat(i, p1 * 3 + 2);
        double conf2 = kpt_mat(i, p2 * 3 + 2);
        if (conf1 >= kpt_threshold && conf2 >= kpt_threshold) {
          int px1 = (int)std::round(kpt_mat(i, p1 * 3 + 0));
          int py1 = (int)std::round(kpt_mat(i, p1 * 3 + 1));
          int px2 = (int)std::round(kpt_mat(i, p2 * 3 + 0));
          int py2 = (int)std::round(kpt_mat(i, p2 * 3 + 1));
          uint8_t lr = LIMB_COLORS[pair_idx][0];
          uint8_t lg = LIMB_COLORS[pair_idx][1];
          uint8_t lb = LIMB_COLORS[pair_idx][2];
          draw_line_rgb(p, orig_w, orig_h, px1, py1, px2, py2, limb_lwd, lr, lg, lb);
        }
      }

      // b) Draw keypoint circles
      int rad = std::max(2, kpt_radius);
      for (int k = 0; k < 17; ++k) {
        double conf = kpt_mat(i, k * 3 + 2);
        if (conf >= kpt_threshold) {
          int kx = (int)std::round(kpt_mat(i, k * 3 + 0));
          int ky = (int)std::round(kpt_mat(i, k * 3 + 1));
          draw_circle_rgb(p, orig_w, orig_h, kx, ky, rad + 1, 255, 255, 255);
          draw_circle_rgb(p, orig_w, orig_h, kx, ky, rad - 1, 0, 229, 255);
        }
      }
    }
  }

  // 4. Draw Modern Telemetry HUD badge if requested
  if (!hud_text.empty()) {
    double eff_hud_scale = (font_scale_hud >= 0.0) ? font_scale_hud : font_scale;
    if (eff_hud_scale > 0.05) {
      draw_hud_modern(p, orig_w, orig_h, hud_text, hud_pos, hud_layout, eff_hud_scale, detailed_telemetry, sparkline);
    }
  }

  return true;
}

// [[Rcpp::export]]
Rcpp::RawVector crop_bgr_cpp(Rcpp::RawVector bm, int x1, int y1, int x2, int y2) {
  SEXP dim_attr = Rf_getAttrib(bm, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return bm;
  int* dims = INTEGER(dim_attr);
  int orig_w = dims[1];
  int orig_h = dims[2];

  x1 = std::max(0, std::min(orig_w - 1, x1));
  y1 = std::max(0, std::min(orig_h - 1, y1));
  x2 = std::max(x1 + 1, std::min(orig_w, x2));
  y2 = std::max(y1 + 1, std::min(orig_h, y2));

  int cw = x2 - x1;
  int ch = y2 - y1;
  const unsigned char* src = RAW(bm);

  Rcpp::RawVector out_crop(3 * cw * ch);
  unsigned char* dst = RAW(out_crop);

  #pragma omp parallel for if(cw * ch > 20000)
  for (int cy = 0; cy < ch; ++cy) {
    int sy = y1 + cy;
    for (int cx = 0; cx < cw; ++cx) {
      int sx = x1 + cx;
      size_t src_idx = (size_t)sx * 3 + (size_t)sy * ((size_t)3 * orig_w);
      size_t dst_idx = (size_t)cx * 3 + (size_t)cy * ((size_t)3 * cw);
      dst[dst_idx + 0] = src[src_idx + 0];
      dst[dst_idx + 1] = src[src_idx + 1];
      dst[dst_idx + 2] = src[src_idx + 2];
    }
  }

  Rcpp::IntegerVector new_dims(3);
  new_dims[0] = 3;
  new_dims[1] = cw;
  new_dims[2] = ch;
  out_crop.attr("dim") = new_dims;

  return out_crop;
}

// [[Rcpp::export]]
bool save_frame_bgr_cpp(Rcpp::RawVector bm, std::string filename, int quality = 90) {
  SEXP dim_attr = Rf_getAttrib(bm, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return false;
  int* dims = INTEGER(dim_attr);
  int orig_w = dims[1];
  int orig_h = dims[2];
  const unsigned char* p = RAW(bm);

  if (filename.size() >= 4) {
    std::string ext = filename.substr(filename.size() - 4);
    for (char &c : ext) c = (char)::tolower(c);
    if (ext == ".bmp") {
      int ret = stbi_write_bmp(filename.c_str(), orig_w, orig_h, 3, p);
      return ret != 0;
    }
    if (ext == ".png") {
      int ret = stbi_write_png(filename.c_str(), orig_w, orig_h, 3, p, orig_w * 3);
      return ret != 0;
    }
  }

  int ret = stbi_write_jpg(filename.c_str(), orig_w, orig_h, 3, p, quality);
  return ret != 0;
}

// [[Rcpp::export]]
bool swap_rgb_bgr_inplace_cpp(Rcpp::RawVector bm) {
  SEXP dim_attr = Rf_getAttrib(bm, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return false;
  int* dims = INTEGER(dim_attr);
  int orig_w = dims[1];
  int orig_h = dims[2];
  unsigned char* p = RAW(bm);
  size_t total_px = (size_t)orig_w * orig_h;

  #pragma omp parallel for if(total_px > 50000)
  for (size_t i = 0; i < total_px; ++i) {
    size_t idx = i * 3;
    unsigned char tmp = p[idx];
    p[idx] = p[idx + 2];
    p[idx + 2] = tmp;
  }
  return true;
}

// [[Rcpp::export]]
Rcpp::RawVector load_frame_bgr_cpp(std::string filename) {
  int orig_w = 0, orig_h = 0, orig_ch = 0;
  unsigned char* data = stbi_load(filename.c_str(), &orig_w, &orig_h, &orig_ch, 3);
  if (!data) return Rcpp::RawVector(0);

  size_t total_bytes = (size_t)orig_w * orig_h * 3;
  Rcpp::RawVector bm(total_bytes);
  std::memcpy(RAW(bm), data, total_bytes);

  stbi_image_free(data);
  bm.attr("dim") = Rcpp::IntegerVector::create(3, orig_w, orig_h);
  return bm;
}

// [[Rcpp::export]]
bool adjust_frame_color_cpp(Rcpp::RawVector bm, double saturation = 1.0, double contrast = 1.0) {
  if (std::abs(saturation - 1.0) < 0.005 && std::abs(contrast - 1.0) < 0.005) {
    return true;
  }
  SEXP dim_attr = Rf_getAttrib(bm, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return false;
  int* dims = INTEGER(dim_attr);
  int w = dims[1];
  int h = dims[2];
  unsigned char* p = RAW(bm);
  size_t total_px = (size_t)w * h;

  int isat = (int)std::round(saturation * 256.0);
  int icont = (int)std::round(contrast * 256.0);

  #pragma omp parallel for schedule(static) if(total_px > 50000)
  for (size_t i = 0; i < total_px; ++i) {
    size_t idx = i * 3;
    int r = p[idx + 0];
    int g = p[idx + 1];
    int b = p[idx + 2];

    // Saturation adjustment via Rec.601 integer luma
    int gray = (77 * r + 150 * g + 29 * b) >> 8;
    int nr = gray + (((r - gray) * isat) >> 8);
    int ng = gray + (((g - gray) * isat) >> 8);
    int nb = gray + (((b - gray) * isat) >> 8);

    // Contrast adjustment around midpoint 128
    if (icont != 256) {
      nr = 128 + (((nr - 128) * icont) >> 8);
      ng = 128 + (((ng - 128) * icont) >> 8);
      nb = 128 + (((nb - 128) * icont) >> 8);
    }

    p[idx + 0] = (unsigned char)(nr < 0 ? 0 : (nr > 255 ? 255 : nr));
    p[idx + 1] = (unsigned char)(ng < 0 ? 0 : (ng > 255 ? 255 : ng));
    p[idx + 2] = (unsigned char)(nb < 0 ? 0 : (nb > 255 ? 255 : nb));
  }
  return true;
}

// ==============================================================================
// NATIVE IMAGE BLUR & SHARPNESS ESTIMATION (VARIANCE OF LAPLACIAN)
// ==============================================================================
static double compute_lum_laplacian_var(const double* lum, int w, int h) {
  if (w < 3 || h < 3) return 0.0;
  double sum = 0.0;
  double sum_sq = 0.0;
  long long count = 0;

  #pragma omp parallel for reduction(+:sum, sum_sq, count) if((long long)w * h > 50000)
  for (int y = 1; y < h - 1; ++y) {
    for (int x = 1; x < w - 1; ++x) {
      double center = lum[x + y * w];
      double lap = lum[(x - 1) + y * w] + lum[(x + 1) + y * w] +
                   lum[x + (y - 1) * w] + lum[x + (y + 1) * w] - 4.0 * center;
      sum += lap;
      sum_sq += lap * lap;
      count++;
    }
  }

  if (count <= 1) return 0.0;
  double mean = sum / (double)count;
  double variance = (sum_sq - (double)count * mean * mean) / (double)(count - 1);
  return (variance < 0.0) ? 0.0 : variance;
}

static double compute_file_blur_impl(const std::string& filename, int max_size) {
  int w = 0, h = 0, channels = 0;
  std::size_t dot_pos = filename.find_last_of(".");
  std::string ext = (dot_pos != std::string::npos) ? filename.substr(dot_pos + 1) : "";
  std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);
  bool is_tiff = (ext == "tif" || ext == "tiff");
  unsigned char *data = nullptr;
  std::vector<unsigned char> tiff_buf;
  bool tiff_read = false;

  if (is_tiff) {
    tiff_read = read_tiff_cpp_impl(filename, w, h, channels, tiff_buf);
    if (tiff_read) data = tiff_buf.data();
  }
  if (!data) {
    data = stbi_load(filename.c_str(), &w, &h, &channels, 1);
  }
  if (!data || w < 3 || h < 3) {
    if (data && !tiff_read) stbi_image_free(data);
    return 0.0;
  }

  int step = 1;
  if (max_size > 0 && (w > max_size || h > max_size)) {
    step = std::max(1, (int)std::floor(std::max(w, h) / (double)max_size));
  }
  int sw = w / step;
  int sh = h / step;
  if (sw < 3 || sh < 3) { step = 1; sw = w; sh = h; }

  std::vector<double> lum(static_cast<std::size_t>(sw) * sh);
  if (is_tiff && channels >= 3) {
    std::size_t plane = static_cast<std::size_t>(w) * h;
    for (int y = 0; y < sh; ++y) {
      int sy = y * step;
      for (int x = 0; x < sw; ++x) {
        int sx = x * step;
        std::size_t idx = sx + static_cast<std::size_t>(w) * sy;
        lum[x + y * sw] = 0.299 * data[idx] + 0.587 * data[idx + plane] + 0.114 * data[idx + 2 * plane];
      }
    }
  } else {
    for (int y = 0; y < sh; ++y) {
      int sy = y * step;
      for (int x = 0; x < sw; ++x) {
        int sx = x * step;
        lum[x + y * sw] = static_cast<double>(data[sx + static_cast<std::size_t>(w) * sy]);
      }
    }
  }

  if (!tiff_read) stbi_image_free(data);
  return compute_lum_laplacian_var(lum.data(), sw, sh);
}

// [[Rcpp::export]]
double image_blur_cpp(SEXP img_sexp, int max_size = 640) {
  if (TYPEOF(img_sexp) == STRSXP) {
    if (Rf_length(img_sexp) == 0) return 0.0;
    std::string fn = Rcpp::as<std::string>(img_sexp);
    return compute_file_blur_impl(fn, max_size);
  }

  IntegerVector dims = Rf_getAttrib(img_sexp, R_DimSymbol);
  if (dims.size() < 2) return 0.0;
  int orig_w = dims[0];
  int orig_h = dims[1];
  int nch = (dims.size() >= 3) ? dims[2] : 1;
  if (orig_w < 3 || orig_h < 3) return 0.0;

  int step = 1;
  if (max_size > 0 && (orig_w > max_size || orig_h > max_size)) {
    step = std::max(1, (int)std::floor(std::max(orig_w, orig_h) / (double)max_size));
  }
  int w = orig_w / step;
  int h = orig_h / step;
  if (w < 3 || h < 3) { step = 1; w = orig_w; h = orig_h; }

  std::vector<double> lum(static_cast<std::size_t>(w) * h);
  std::size_t plane = static_cast<std::size_t>(orig_w) * orig_h;

  if (TYPEOF(img_sexp) == RAWSXP) {
    Rcpp::RawVector rv(img_sexp);
    const unsigned char* p = RAW(rv);
    if (nch >= 3) {
      const unsigned char* pr = p;
      const unsigned char* pg = p + plane;
      const unsigned char* pb = p + 2 * plane;
      for (int y = 0; y < h; ++y) {
        int sy = y * step;
        for (int x = 0; x < w; ++x) {
          int sx = x * step;
          std::size_t idx = sx + static_cast<std::size_t>(orig_w) * sy;
          lum[x + y * w] = 0.299 * pr[idx] + 0.587 * pg[idx] + 0.114 * pb[idx];
        }
      }
    } else {
      for (int y = 0; y < h; ++y) {
        int sy = y * step;
        for (int x = 0; x < w; ++x) {
          int sx = x * step;
          std::size_t idx = sx + static_cast<std::size_t>(orig_w) * sy;
          lum[x + y * w] = static_cast<double>(p[idx]);
        }
      }
    }
  } else {
    Rcpp::NumericVector nv(img_sexp);
    const double* p = nv.begin();
    double mult = 1.0;
    double max_val = 0.0;
    std::size_t chk = std::min(plane, (std::size_t)1000);
    for (std::size_t i = 0; i < chk; ++i) if (p[i] > max_val) max_val = p[i];
    if (max_val <= 1.05) mult = 255.0;

    if (nch >= 3) {
      const double* pr = p;
      const double* pg = p + plane;
      const double* pb = p + 2 * plane;
      for (int y = 0; y < h; ++y) {
        int sy = y * step;
        for (int x = 0; x < w; ++x) {
          int sx = x * step;
          std::size_t idx = sx + static_cast<std::size_t>(orig_w) * sy;
          lum[x + y * w] = mult * (0.299 * pr[idx] + 0.587 * pg[idx] + 0.114 * pb[idx]);
        }
      }
    } else {
      for (int y = 0; y < h; ++y) {
        int sy = y * step;
        for (int x = 0; x < w; ++x) {
          int sx = x * step;
          std::size_t idx = sx + static_cast<std::size_t>(orig_w) * sy;
          lum[x + y * w] = mult * p[idx];
        }
      }
    }
  }

  return compute_lum_laplacian_var(lum.data(), w, h);
}

// [[Rcpp::export]]
Rcpp::NumericVector images_blur_cpp(Rcpp::CharacterVector files, int max_size = 640) {
  int n = files.size();
  std::vector<std::string> fnames(n);
  for (int i = 0; i < n; ++i) {
    fnames[i] = Rcpp::as<std::string>(files[i]);
  }

  Rcpp::NumericVector out(n);
  #pragma omp parallel for schedule(dynamic) if(n > 4)
  for (int i = 0; i < n; ++i) {
    out[i] = compute_file_blur_impl(fnames[i], max_size);
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::LogicalVector convert_frames_to_jpg_cpp(Rcpp::CharacterVector src_files,
                                              Rcpp::CharacterVector dst_files,
                                              int quality = 95,
                                              bool remove_src = true) {
  int n = src_files.size();
  if (dst_files.size() != n) return Rcpp::LogicalVector(0);
  if (quality < 1) quality = 1;
  if (quality > 100) quality = 100;

  std::vector<std::string> srcs(n);
  std::vector<std::string> dsts(n);
  for (int i = 0; i < n; ++i) {
    srcs[i] = Rcpp::as<std::string>(src_files[i]);
    dsts[i] = Rcpp::as<std::string>(dst_files[i]);
  }

  std::vector<int> ok(n, 0);

  #pragma omp parallel for schedule(dynamic) if(n > 1)
  for (int i = 0; i < n; ++i) {
    int w = 0, h = 0, ch = 0;
    unsigned char* data = stbi_load(srcs[i].c_str(), &w, &h, &ch, 3);
    if (data) {
      int ret = stbi_write_jpg(dsts[i].c_str(), w, h, 3, data, quality);
      stbi_image_free(data);
      if (ret != 0) {
        ok[i] = 1;
        if (remove_src) {
          std::remove(srcs[i].c_str());
        }
      }
    }
  }

  Rcpp::LogicalVector res(n);
  for (int i = 0; i < n; ++i) res[i] = (ok[i] != 0);
  return res;
}

// [[Rcpp::export]]
void update_video_heatmap_cpp(Rcpp::NumericMatrix heatmap,
                              Rcpp::NumericVector xmin,
                              Rcpp::NumericVector ymin,
                              Rcpp::NumericVector xmax,
                              Rcpp::NumericVector ymax,
                              Rcpp::NumericVector scores,
                              double decay = 0.98,
                              bool draw_on_bm = false,
                              Rcpp::Nullable<Rcpp::RawVector> bm = R_NilValue,
                              double alpha = 0.75) {
  int hm_w = heatmap.nrow();
  int hm_h = heatmap.ncol();
  if (hm_w <= 0 || hm_h <= 0) return;
  double* hm = REAL(heatmap);
  size_t total_hm = (size_t)hm_w * hm_h;

  if (decay > 0.0 && decay < 1.0) {
    for (size_t k = 0; k < total_hm; ++k) {
      hm[k] *= decay;
    }
  }

  int n_dets = xmin.size();
  for (int i = 0; i < n_dets; ++i) {
    double x1 = xmin[i], y1 = ymin[i], x2 = xmax[i], y2 = ymax[i];
    double sc = (i < scores.size()) ? scores[i] : 1.0;
    double cx = 0.5 * (x1 + x2);
    double cy = 0.5 * (y1 + y2);
    double sx = std::max(4.0, (x2 - x1) * 0.35);
    double sy = std::max(4.0, (y2 - y1) * 0.35);
    double inv_2sx2 = 1.0 / (2.0 * sx * sx);
    double inv_2sy2 = 1.0 / (2.0 * sy * sy);

    int bx1 = std::max(0, (int)std::floor(cx - 2.5 * sx));
    int bx2 = std::min(hm_w - 1, (int)std::ceil(cx + 2.5 * sx));
    int by1 = std::max(0, (int)std::floor(cy - 2.5 * sy));
    int by2 = std::min(hm_h - 1, (int)std::ceil(cy + 2.5 * sy));

    for (int y = by1; y <= by2; ++y) {
      double dy = (double)y - cy;
      double dy2 = dy * dy * inv_2sy2;
      for (int x = bx1; x <= bx2; ++x) {
        double dx = (double)x - cx;
        double val = sc * std::exp(-(dx * dx * inv_2sx2 + dy2));
        hm[(size_t)y * hm_w + x] += val;
      }
    }
  }

  if (draw_on_bm && bm.isNotNull()) {
    Rcpp::RawVector bm_vec(bm);
    SEXP dim_attr = Rf_getAttrib(bm_vec, R_DimSymbol);
    if (dim_attr == R_NilValue || Rf_length(dim_attr) < 3) return;
    int* dims = INTEGER(dim_attr);
    int ch = dims[0];
    int orig_w = dims[1];
    int orig_h = dims[2];
    if (orig_w <= 0 || orig_h <= 0) return;

    double max_v = 0.0;
    for (size_t k = 0; k < total_hm; ++k) {
      if (hm[k] > max_v) max_v = hm[k];
    }
    if (max_v < 1e-4) return;
    double inv_max = 1.0 / max_v;
    unsigned char* p = RAW(bm_vec);
    double scale_x = (double)hm_w / (double)orig_w;
    double scale_y = (double)hm_h / (double)orig_h;

    #pragma omp parallel for schedule(static) if(orig_h > 100)
    for (int y = 0; y < orig_h; ++y) {
      int hy = std::min(hm_h - 1, (int)(y * scale_y));
      size_t row_off = (size_t)y * orig_w * ch;
      for (int x = 0; x < orig_w; ++x) {
        int hx = std::min(hm_w - 1, (int)(x * scale_x));
        double v = hm[(size_t)hy * hm_w + hx] * inv_max;
        if (v < 0.05) continue;
        if (v > 1.0) v = 1.0;

        // Jet/Turbo thermal colormap (blue -> cyan -> yellow -> red)
        uint8_t cr = 0, cg = 0, cb = 0;
        if (v < 0.25) {
          double t = v * 4.0;
          cr = 0; cg = (uint8_t)(t * 255.0); cb = 255;
        } else if (v < 0.5) {
          double t = (v - 0.25) * 4.0;
          cr = 0; cg = 255; cb = (uint8_t)((1.0 - t) * 255.0);
        } else if (v < 0.75) {
          double t = (v - 0.5) * 4.0;
          cr = (uint8_t)(t * 255.0); cg = 255; cb = 0;
        } else {
          double t = (v - 0.75) * 4.0;
          cr = 255; cg = (uint8_t)((1.0 - t) * 255.0); cb = 0;
        }

        int a_eff = (int)std::round(alpha * std::min(1.0, v * 1.4) * 256.0);
        int inv_a = 256 - a_eff;
        size_t idx = row_off + (size_t)x * ch;
        if (ch == 4) {
          // BGR32 buffer
          p[idx + 0] = (uint8_t)(((int)p[idx + 0] * inv_a + (int)cb * a_eff) >> 8);
          p[idx + 1] = (uint8_t)(((int)p[idx + 1] * inv_a + (int)cg * a_eff) >> 8);
          p[idx + 2] = (uint8_t)(((int)p[idx + 2] * inv_a + (int)cr * a_eff) >> 8);
        } else {
          // RGB24 buffer
          p[idx + 0] = (uint8_t)(((int)p[idx + 0] * inv_a + (int)cr * a_eff) >> 8);
          p[idx + 1] = (uint8_t)(((int)p[idx + 1] * inv_a + (int)cg * a_eff) >> 8);
          p[idx + 2] = (uint8_t)(((int)p[idx + 2] * inv_a + (int)cb * a_eff) >> 8);
        }
      }
    }
  }
}
