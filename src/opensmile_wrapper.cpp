// OpenSMILE C++ Wrapper for R
// Provides direct C++ integration for OpenSMILE feature extraction
// [[Rcpp::plugins(cpp11)]]

#include <Rcpp.h>
#include <vector>
#include <string>
#include <memory>
#include <cstring>
#include <cstdlib>
#include <climits>
#include <clocale>
#include <fstream>
#include <thread>

// OpenSMILE C API
extern "C" {
#include <smileapi/SMILEapi.h>
}
// Not inside "C": it declares the C++ stream replacements.
#include <smileutil/smileConsole.h>

// libopensmile.a never writes to stdout/stderr itself (CRAN's compiled-code
// policy); it hands finished text to the writers installed here. R's console
// API is main-thread only, so messages emitted by openSMILE's worker threads
// are dropped rather than calling into R off-thread.
namespace {

std::thread::id superassp_smile_console_thread;
bool superassp_smile_console_installed = false;

void superassp_smile_write(const char *text, size_t len, bool to_err) {
  const size_t kChunk = 4096;  // R's console buffer is bounded; feed it in pieces
  if (text == nullptr || len == 0) return;
  if (std::this_thread::get_id() != superassp_smile_console_thread) return;
  while (len > 0) {
    const size_t n = len < kChunk ? len : kChunk;
    if (to_err) {
      REprintf("%.*s", static_cast<int>(n), text);
    } else {
      Rprintf("%.*s", static_cast<int>(n), text);
    }
    text += n;
    len -= n;
  }
}

void superassp_smile_write_out(const char *text, size_t len) {
  superassp_smile_write(text, len, false);
}

void superassp_smile_write_err(const char *text, size_t len) {
  superassp_smile_write(text, len, true);
}

void superassp_install_smile_console() {
  if (superassp_smile_console_installed) return;
  superassp_smile_console_thread = std::this_thread::get_id();
  smile_console_set_writer(superassp_smile_write_out, superassp_smile_write_err);
  superassp_smile_console_installed = true;
}

}  // namespace

using namespace Rcpp;

// CI diagnostic: windows-latest R CMD check has been dying silently (no
// testthat output, no R error) while extracting eGeMAPS/GeMAPS/ComParE
// features. Unlike a normal R error, a native crash here leaves no trace in
// the check log because the process terminates mid-write. This trace, gated
// by an env var so normal runs stay silent, prints and hard-flushes before
// and after every openSMILE C API call so a windows-latest CI run pinpoints
// which call kills the process. Remove once the windows crash is root-caused
// and fixed; see R-CMD-check.yaml for where SUPERASSP_OPENSMILE_TRACE is set.
static bool opensmile_trace_enabled() {
  const char *v = std::getenv("SUPERASSP_OPENSMILE_TRACE");
  return v != nullptr && v[0] != '\0' && std::strcmp(v, "0") != 0;
}

#define OPENSMILE_TRACE(msg) do { \
  if (opensmile_trace_enabled()) { \
    Rcpp::Rcout << "[opensmile_trace] " << msg << std::endl; \
    R_FlushConsole(); \
  } \
} while (0)

// Feature collector class to store results from callback
class FeatureCollector {
public:
  std::vector<float> features;
  std::vector<std::string> feature_names;
  bool collected;
  bool verbose;
  
  FeatureCollector(bool v = false) : collected(false), verbose(v) {}
  
  void collect(const float *data, long vectorSize) {
    if (verbose) {
      Rcpp::Rcout << "Callback triggered! vectorSize = " << vectorSize << "\n";
    }
    features.clear();
    features.reserve(vectorSize);
    for (long i = 0; i < vectorSize; i++) {
      features.push_back(data[i]);
    }
    collected = true;
  }
};

// C callback wrapper (OpenSMILE expects C linkage)
extern "C" {
  static bool feature_callback(const float *data, long vectorSize, void *param) {
    FeatureCollector *collector = static_cast<FeatureCollector*>(param);
    collector->collect(data, vectorSize);
    return true;  // Continue processing
  }
}

// smile_error_msg() is often empty; the reason is only in openSMILE's log.
extern "C" {
  static void error_log_callback(smileobj_t *, smilelogmsg_t message, void *param) {
    if (message.type != SMILE_LOG_ERROR || message.text == NULL) return;
    std::string *log = static_cast<std::string*>(param);
    if (log->size() < 2000) *log += std::string("\n") + message.text;
  }
}

// Runs one configuration over an in-memory signal. `data` is in the format the
// config's externalAudio component declares. The config reads
// \cm[nsamples] as that component's buffer size: a write larger than the
// buffer is rejected whole, so it has to hold the entire signal.
// Returns an empty list when openSMILE emits no features (signal too short).
static Rcpp::List run_smile(const void *data, int n_bytes, long n_samples,
                            const std::string &config_file,
                            const std::string &label, bool verbose,
                            const std::string &sample_rate = "") {
  superassp_install_smile_console();

  // Both are pointed at by openSMILE callbacks: declare them before `smile`
  // so that they outlive it.
  FeatureCollector collector(verbose);
  std::string log;
  std::unique_ptr<smileobj_t, void (*)(smileobj_t *)> smile(smile_new(), smile_free);
  if (!smile) Rcpp::stop("Failed to create OpenSMILE instance");
  auto check = [&](smileres_t res, const char *what) {
    if (res == SMILE_SUCCESS) return;
    const char *error = smile_error_msg(smile.get());
    Rcpp::stop(std::string(what) + ": " + (error ? error : "") + log);
  };
  smile_set_log_callback(smile.get(), error_log_callback, &log);

  const std::string nsamples = std::to_string(n_samples > 0 ? n_samples : 1);
  std::vector<smileopt_t> options = {{"nsamples", nsamples.c_str()}};
  if (!sample_rate.empty()) options.push_back({"samplerate", sample_rate.c_str()});

  // openSMILE sets LC_NUMERIC to en_US and leaves it there; R requires "C".
  const std::string numeric_locale = std::setlocale(LC_NUMERIC, NULL);
  OPENSMILE_TRACE("smile_initialize() with config=" << config_file);
  const smileres_t init = smile_initialize(smile.get(), config_file.c_str(),
                                           static_cast<int>(options.size()), options.data(),
                                           1,      // Log level 1 = warnings only
                                           0,      // Debug off
                                           0,      // Console output off
                                           NULL);  // No log file
  std::setlocale(LC_NUMERIC, numeric_locale.c_str());
  check(init, "Failed to initialize OpenSMILE");

  check(smile_extsink_set_data_callback(smile.get(), "functionals",
                                        feature_callback, &collector),
        "Failed to set data callback");
  OPENSMILE_TRACE("writing " << n_bytes << " bytes");
  check(smile_extaudiosource_write_data(smile.get(), "externalAudio", data, n_bytes),
        "Failed to write audio to OpenSMILE");
  check(smile_extaudiosource_set_external_eoi(smile.get(), "externalAudio"),
        "Failed to set end of input");
  OPENSMILE_TRACE("calling smile_run()");
  check(smile_run(smile.get()), "OpenSMILE processing failed");
  OPENSMILE_TRACE("smile_run() done, collected=" << collector.collected);

  Rcpp::List result = Rcpp::List::create();
  if (!collector.collected) return result;

  long n_names = 0;
  check(smile_extsink_get_num_elements(smile.get(), "functionals", &n_names),
        "Failed to get number of features");
  if (static_cast<size_t>(n_names) != collector.features.size()) {
    Rcpp::stop("OpenSMILE returned " + std::to_string(collector.features.size()) +
               " values but " + std::to_string(n_names) + " names");
  }
  for (long i = 0; i < n_names; i++) {
    const char *name = NULL;
    check(smile_extsink_get_element_name(smile.get(), "functionals", i, &name),
          "Failed to get feature name");
    result[std::string(name)] = collector.features[i];
  }
  if (verbose) {
    Rcpp::Rcout << label << ": " << result.size() << " features\n";
  }
  return result;
}

//' Generic OpenSMILE Feature Extraction (C++ Implementation)
//'
//' Extracts acoustic features using any OpenSMILE configuration file
//' via the OpenSMILE C++ library directly.
//'
//' @param audio_obj An AsspDataObj containing audio data
//' @param config_file Path to OpenSMILE configuration file
//' @param feature_set_name Name of feature set (for verbose output)
//' @param verbose Print processing information (default: FALSE)
//' @return Named list with acoustic features
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List opensmile_extract_cpp(SEXP audio_obj,
                            std::string config_file,
                            std::string feature_set_name = "features",
                            bool verbose = false) {
  OPENSMILE_TRACE("opensmile_extract_cpp() entered, feature_set_name=" << feature_set_name);

  // Validate input
  if (!Rf_inherits(audio_obj, "AsspDataObj")) {
    stop("Input must be an AsspDataObj");
  }
  List audio_list(audio_obj);
  if (!audio_list.containsElementNamed("audio")) {
    stop("AsspDataObj must contain 'audio' track");
  }

  IntegerMatrix audio_matrix = audio_list["audio"];
  const int n_samples = audio_matrix.nrow();
  if (verbose) {
    Rcout << "OpenSMILE " << feature_set_name << " extraction\n";
    Rcout << "Audio: " << n_samples << " samples at "
          << as<int>(audio_list.attr("sampleRate")) << " Hz\n";
    Rcout << "Config: " << config_file << "\n";
  }

  // 16-bit PCM, first channel only
  std::vector<int16_t> pcm_data(n_samples);
  for (int i = 0; i < n_samples; i++) {
    pcm_data[i] = static_cast<int16_t>(audio_matrix(i, 0));
  }

  List result = run_smile(pcm_data.data(), n_samples * sizeof(int16_t), n_samples,
                          config_file, feature_set_name, verbose);
  if (result.size() == 0) {
    stop("No features were extracted; the signal is too short");
  }
  return result;
}

//' OpenSMILE GeMAPS Feature Extraction (C++ Implementation)
//'
//' Wrapper function for GeMAPS feature extraction
//'
//' @param audio_obj An AsspDataObj containing audio data
//' @param config_file Path to OpenSMILE configuration file
//' @param verbose Print processing information (default: FALSE)
//' @return Named list with 62 GeMAPS features
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List opensmile_gemaps_cpp(SEXP audio_obj,
                          std::string config_file,
                          bool verbose = false) {
  return opensmile_extract_cpp(audio_obj, config_file, "GeMAPS", verbose);
}

// emobase on the file's own rate and channels. `samples` is interleaved s32 as
// av::read_audio_bin() returns it. The float conversion and mono mixdown are
// those of openSMILE's WAV reader (smilePcm_convertSamples and
// smilePcm_convertFloatSamples), so 16-bit, 24-bit and float input give what
// SMILExtract computes from the file. av delivers float files as s32 with full
// scale 2^31 (and clips beyond it); integer files carry their value in the top
// bits, and openSMILE divides those by 32767.
// Returns an empty list if the signal is too short for one frame.
//
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List opensmile_emobase_cpp(IntegerVector samples, int channels, int sample_rate,
                           bool float_input, std::string config_file,
                           bool verbose = false) {
  if (channels < 1 || sample_rate < 1) {
    stop("channels and sample_rate must be positive");
  }
  const R_xlen_t n = samples.size() / channels;
  if (n * sizeof(float) > static_cast<size_t>(INT_MAX)) {
    stop("Signal too long for openSMILE");
  }
  const int *s32 = INTEGER(samples);  // INT_MIN is a sample here, not NA
  const double unit = float_input ? 2147483648.0 : 65536.0;
  const float peak = float_input ? 1.0f : 32767.0f;
  std::vector<float> pcm(n);
  for (R_xlen_t i = 0; i < n; i++) {
    float t = 0.0f;
    for (int c = 0; c < channels; c++) {
      t += static_cast<float>(s32[i * channels + c] / unit);
    }
    pcm[i] = (t / static_cast<float>(channels)) / peak;
  }
  return run_smile(pcm.data(), static_cast<int>(n * sizeof(float)), static_cast<long>(n),
                   config_file, "emobase", verbose, std::to_string(sample_rate));
}
