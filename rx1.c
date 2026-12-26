// rx1.c — приёмник PlutoSDR + собственный FFT + FFT shift + бабочка
// + согласованный RRC + DC removal + выборка символов
// + символьная синхронизация (глобальная фаза, метрика |I|*|Q|)
// + частотная коррекция:
//     - метод 1: петля Костаса с детектором на 4-й степени
//     - метод 2: оценка по преамбуле (два одинаковых блока)
// CSV-выгрузка для визуализации.

#include <SoapySDR/Device.h>
#include <SoapySDR/Formats.h>

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define SAMP_RATE    1000000.0
#define SYMBOL_RATE  100000.0
#define UPSAMPLE     10
#define SPAN         8
#define TAPS         (SPAN * UPSAMPLE)   // 80
#define RRC_ALPHA    0.35f

#define FFT_SIZE     1024
#define MAX_SYMBOLS  4096
#define MAX_SAMPLES  32768

#define POWER_THRESHOLD  1e-5f           // -50 dBFS
#define PREAMBLE_SYMBOLS 64              // должно совпадать с test2.c

typedef struct { float re, im; } cfloat;

static inline cfloat cf(float re, float im) { cfloat z = {re, im}; return z; }
static inline cfloat cf_add(cfloat a, cfloat b) { return cf(a.re + b.re, a.im + b.im); }
static inline cfloat cf_sub(cfloat a, cfloat b) { return cf(a.re - b.re, a.im - b.im); }
static inline cfloat cf_mul(cfloat a, cfloat b) {
    return cf(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
static inline float cf_abs(cfloat a) { return sqrtf(a.re * a.re + a.im * a.im); }
static inline cfloat cf_polar(float phase) { return cf(cosf(phase), sinf(phase)); }
static inline cfloat cf_scale(cfloat a, float s) { return cf(a.re * s, a.im * s); }
static inline cfloat cf_conj(cfloat a) { return cf(a.re, -a.im); }

// ============================================================
// 1. СОБСТВЕННЫЙ FFT
// ============================================================
static void bit_reverse(cfloat* a, int n)
{
    int j = 0;
    for (int i = 1; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cfloat t = a[i]; a[i] = a[j]; a[j] = t; }
    }
}

static inline void butterfly(cfloat* a, cfloat* b, cfloat W)
{
    cfloat t  = cf_mul(*b, W);
    cfloat an = cf_add(*a, t);
    cfloat bn = cf_sub(*a, t);
    *a = an;
    *b = bn;
}

static void fft(cfloat* a, int n)
{
    bit_reverse(a, n);
    for (int len = 2; len <= n; len <<= 1) {
        double ang = -2.0 * M_PI / len;
        cfloat wlen = cf((float)cos(ang), (float)sin(ang));
        for (int i = 0; i < n; i += len) {
            cfloat w = cf(1.0f, 0.0f);
            for (int j = 0; j < len / 2; j++) {
                butterfly(&a[i + j], &a[i + j + len / 2], w);
                w = cf_mul(w, wlen);
            }
        }
    }
}

static void fft_shift(cfloat* a, int n)
{
    int half = n / 2;
    for (int i = 0; i < half; i++) {
        cfloat t = a[i];
        a[i] = a[i + half];
        a[i + half] = t;
    }
}

// ============================================================
// 2. СОГЛАСОВАННЫЙ ФИЛЬТР RRC
// ============================================================
static void make_rrc_taps(float* taps, int ntaps)
{
    float alpha = RRC_ALPHA;
    float sum = 0.0f;
    for (int i = 0; i < ntaps; i++) {
        float t = (float)(i - ntaps / 2) / UPSAMPLE;
        float v;
        if (fabsf(t) < 1e-6f) {
            v = 1.0f - alpha + (4.0f * alpha / (float)M_PI);
        } else if (fabsf(fabsf(t) - 1.0f / (4.0f * alpha)) < 1e-6f) {
            float t1 = (1.0f + 2.0f / (float)M_PI) * sinf((float)M_PI / (4.0f * alpha));
            float t2 = (1.0f - 2.0f / (float)M_PI) * cosf((float)M_PI / (4.0f * alpha));
            v = (alpha / sqrtf(2.0f)) * (t1 + t2);
        } else {
            float num = sinf((float)M_PI * t * (1.0f - alpha))
            + 4.0f * alpha * t * cosf((float)M_PI * t * (1.0f + alpha));
            float den = (float)M_PI * t * (1.0f - powf(4.0f * alpha * t, 2.0f));
            v = num / den;
        }
        taps[i] = v;
        sum += v;
    }
    for (int i = 0; i < ntaps; i++) taps[i] /= sum;
}

static void fir_filter(const cfloat* in, int nin,
                       const float* taps, int ntaps,
                       cfloat* out)
{
    for (int i = 0; i < nin; i++) {
        cfloat acc = cf(0, 0);
        for (int j = 0; j < ntaps; j++) {
            int k = i - j;
            if (k >= 0) acc = cf_add(acc, cf_scale(in[k], taps[j]));
        }
        out[i] = acc;
    }
}

// ============================================================
// 3. ВЫБОРКА СИМВОЛОВ
// ============================================================
static int symbol_sample(const cfloat* filt, int nfilt,
                         int upsample, int phase,
                         cfloat* syms, int max_syms)
{
    int cnt = 0;
    for (int i = phase; i < nfilt && cnt < max_syms; i += upsample)
        syms[cnt++] = filt[i];
    return cnt;
}

// ============================================================
// 4. СИМВОЛЬНАЯ СИНХРОНИЗАЦИЯ (метрика |I|*|Q|)
// ============================================================
static int find_best_phase(const cfloat* filt, int nfilt, int upsample,
                           float* best_score_out)
{
    int best_phase = 0;
    float best_score = -1e30f;
    cfloat syms[2048];

    for (int ph = 0; ph < upsample; ph++) {
        int ns = symbol_sample(filt, nfilt, upsample, ph, syms, 2048);
        if (ns < 32) continue;

        float score_sum = 0.0f;
        for (int i = 0; i < ns; i++) {
            score_sum += fabsf(syms[i].re) * fabsf(syms[i].im);
        }
        score_sum /= (float)ns;

        if (score_sum > best_score) {
            best_score = score_sum;
            best_phase = ph;
        }
    }
    if (best_score_out) *best_score_out = best_score;
    return best_phase;
}

// ============================================================
// 5a. ПЕТЛЯ КОСТАСА с детектором на 4-й степени (QPSK)
// ============================================================
typedef struct {
    float phase;
    float freq;
    float Kp;
    float Ki;
} CostasLoop;

static void costas_init(CostasLoop* c)
{
    c->phase = 0.0f;
    c->freq  = 0.0f;
    c->Kp    = 0.005f;    // уменьшено (детектор на 4-й степени имеет большую крутизну)
    c->Ki    = 0.0001f;   // уменьшено
}

static cfloat costas_process(CostasLoop* c, cfloat sym)
{
    cfloat rot = cf_mul(sym, cf_polar(-c->phase));

    // Детектор на 4-й степени (QPSK):
    // s^4 — убирает модуляцию, остаётся sin(4θ)
    cfloat s2 = cf_mul(rot, rot);
    cfloat s4 = cf_mul(s2, s2);
    float err = s4.im / (cf_abs(s4) + 1e-6f);

    c->freq  += c->Ki * err;
    c->phase += c->Kp * err + c->freq;

    if (c->phase >  (float)M_PI) c->phase -= 2.0f * (float)M_PI;
    if (c->phase < -(float)M_PI) c->phase += 2.0f * (float)M_PI;

    return rot;
}

// ============================================================
// 5b. ОЦЕНКА ЧАСТОТНОГО СМЕЩЕНИЯ ПО ПРЕАМБУЛЕ
// ============================================================
// Оценка: eps_hat = arg( Σ_{l=L}^{N_t-1} y[l+N_t] * conj(y[l]) ) / (2π N_t)
static float estimate_eps_from_preamble(const cfloat* syms, int nsyms)
{
    if (nsyms < PREAMBLE_SYMBOLS * 2 + 2) return 0.0f;

    int L = 2;  // длина импульсной характеристики радиоканала
    cfloat sum = cf(0, 0);

    for (int l = L; l < PREAMBLE_SYMBOLS; l++) {
        cfloat prod = cf_mul(syms[l + PREAMBLE_SYMBOLS], cf_conj(syms[l]));
        sum = cf_add(sum, prod);
    }

    float arg = atan2f(sum.im, sum.re);
    float eps_hat = arg / (2.0f * (float)M_PI * (float)PREAMBLE_SYMBOLS);

    // Ограничиваем разумным диапазоном
    if (eps_hat >  0.5f) eps_hat -= 1.0f;
    if (eps_hat < -0.5f) eps_hat += 1.0f;

    return eps_hat;
}

// ============================================================
// CSV-выгрузка
// ============================================================
static void save_spectrum_csv(const char* fname, const float* spec, int n)
{
    FILE* f = fopen(fname, "w");
    if (!f) return;
    fprintf(f, "bin,db\n");
    for (int i = 0; i < n; i++) fprintf(f, "%d,%.4f\n", i, spec[i]);
    fclose(f);
}

static void save_time_csv(const char* fname, const cfloat* x, int n)
{
    FILE* f = fopen(fname, "w");
    if (!f) return;
    fprintf(f, "n,i,q\n");
    for (int i = 0; i < n; i++) fprintf(f, "%d,%.6f,%.6f\n", i, x[i].re, x[i].im);
    fclose(f);
}

static void save_const_csv(const char* fname, const cfloat* syms, int n)
{
    FILE* f = fopen(fname, "w");
    if (!f) return;
    fprintf(f, "i,q\n");
    for (int i = 0; i < n; i++) fprintf(f, "%d,%.6f,%.6f\n", i, syms[i].re, syms[i].im);
    fclose(f);
}

// ============================================================
// Глобальное состояние
// ============================================================
static int g_best_phase = -1;
static int g_phase_counter = 0;
static int g_phase_recheck_every = 100;
static float g_eps_preamble = 0.0f;   // оценка ε̂ по преамбуле (глобальная)
static int g_preamble_estimated = 0;

// ============================================================
// Обработка одного блока CS16
// ============================================================
static void process_block(const int16_t* buf, int nsamples,
                          const float* rrc_taps,
                          CostasLoop* costas,
                          int block_index,
                          int* signal_blocks,
                          int save_csv)
{
    static cfloat x[MAX_SAMPLES];
    static cfloat spec[FFT_SIZE];
    static cfloat filt[MAX_SAMPLES];
    static cfloat syms_before[MAX_SYMBOLS];
    static cfloat syms_costas[MAX_SYMBOLS];
    static cfloat syms_preamble[MAX_SYMBOLS];

    if (nsamples > MAX_SAMPLES) nsamples = MAX_SAMPLES;

    // 1. CS16 -> complex + мощность
    float power = 0.0f;
    for (int i = 0; i < nsamples; i++) {
        x[i] = cf(buf[2*i] / 32768.0f, buf[2*i + 1] / 32768.0f);
        power += x[i].re * x[i].re + x[i].im * x[i].im;
    }
    power /= (float)nsamples;
    float power_dbfs = 10.0f * log10f(power + 1e-12f);

    if (power < POWER_THRESHOLD) {
        printf("[block %d] power=%.6f (%.1f dBFS) — шум, пропуск\n",
               block_index, power, power_dbfs);
        return;
    }
    (*signal_blocks)++;

    // 2. DC removal
    float mean_i = 0.0f, mean_q = 0.0f;
    for (int i = 0; i < nsamples; i++) {
        mean_i += x[i].re;
        mean_q += x[i].im;
    }
    mean_i /= (float)nsamples;
    mean_q /= (float)nsamples;
    for (int i = 0; i < nsamples; i++) {
        x[i].re -= mean_i;
        x[i].im -= mean_q;
    }

    // 3. Спектр
    int nfft = (nsamples < FFT_SIZE) ? nsamples : FFT_SIZE;
    for (int i = 0; i < FFT_SIZE; i++) spec[i] = (i < nfft) ? x[i] : cf(0, 0);
    fft(spec, FFT_SIZE);
    fft_shift(spec, FFT_SIZE);

    float spec_db[FFT_SIZE];
    for (int i = 0; i < FFT_SIZE; i++) {
        float mag = cf_abs(spec[i]) + 1e-9f;
        spec_db[i] = 20.0f * log10f(mag);
    }

    // 4. Согласованный фильтр
    fir_filter(x, nsamples, rrc_taps, TAPS, filt);

    // 5. Символьная синхронизация (глобальная фаза)
    float best_score = 0.0f;
    int best_ph;
    if (g_best_phase < 0) {
        best_ph = find_best_phase(filt, nsamples, UPSAMPLE, &best_score);
        g_best_phase = best_ph;
        printf("[block %d] Первый захват фазы: best_phase=%d/%d, score=%.4f\n",
               block_index, best_ph, UPSAMPLE, best_score);
    } else {
        best_ph = g_best_phase;
        cfloat tmp[2048];
        int ns = symbol_sample(filt, nsamples, UPSAMPLE, best_ph, tmp, 2048);
        float score_sum = 0.0f;
        for (int i = 0; i < ns; i++) {
            score_sum += fabsf(tmp[i].re) * fabsf(tmp[i].im);
        }
        best_score = (ns > 0) ? (score_sum / (float)ns) : 0.0f;

        g_phase_counter++;
        if (g_phase_counter >= g_phase_recheck_every) {
            float new_score = 0.0f;
            int new_ph = find_best_phase(filt, nsamples, UPSAMPLE, &new_score);
            if (new_score > best_score + 0.02f) {
                printf("[block %d] Перезахват фазы: %d -> %d (score %.4f -> %.4f)\n",
                       block_index, g_best_phase, new_ph, best_score, new_score);
                g_best_phase = new_ph;
                best_ph = new_ph;
                best_score = new_score;
            }
            g_phase_counter = 0;
        }
    }

    // 6. Выборка символов
    int ns_before = symbol_sample(filt, nsamples, UPSAMPLE, best_ph,
                                  syms_before, MAX_SYMBOLS);

    // 7. Петля Костаса (метод 1)
    for (int i = 0; i < ns_before; i++)
        syms_costas[i] = costas_process(costas, syms_before[i]);

    // 8. Оценка по преамбуле (метод 2) — один раз
    if (!g_preamble_estimated && ns_before > PREAMBLE_SYMBOLS * 2 + 10) {
        float eps = estimate_eps_from_preamble(syms_before, ns_before);
        g_eps_preamble = eps;
        g_preamble_estimated = 1;
        printf("[block %d] Оценка по преамбуле: ε̂ = %.6f (f_o ≈ %.1f Гц)\n",
               block_index, eps, eps * SYMBOL_RATE);
    }

    // 9. Коррекция по преамбуле (применяем всегда после оценки)
    if (g_preamble_estimated) {
        for (int i = 0; i < ns_before; i++) {
            float phase = 2.0f * (float)M_PI * g_eps_preamble * i;
            cfloat rot = cf(cosf(-phase), sinf(-phase));
            syms_preamble[i] = cf_mul(syms_before[i], rot);
        }
    } else {
        for (int i = 0; i < ns_before; i++)
            syms_preamble[i] = syms_before[i];
    }

    // 10. Статистика
    printf("[block %d] nsamples=%d  power=%.6f (%.1f dBFS)  "
    "best_phase=%d/%d  best_score=%.4f  "
    "costas_freq=%.6f  costas_phase=%.6f  "
    "eps_preamble=%.6f  nsym=%d\n",
    block_index, nsamples, power, power_dbfs,
    best_ph, UPSAMPLE, best_score,
    costas->freq, costas->phase,
    g_eps_preamble, ns_before);

    // 11. CSV (первые 5 сигнальных блоков)
    if (save_csv && *signal_blocks <= 5) {
        int idx = *signal_blocks - 1;
        char fn[64];
        snprintf(fn, sizeof(fn), "spectrum_%d.csv", idx);
        save_spectrum_csv(fn, spec_db, FFT_SIZE);
        snprintf(fn, sizeof(fn), "time_%d.csv", idx);
        save_time_csv(fn, x, (nsamples < 512) ? nsamples : 512);
        snprintf(fn, sizeof(fn), "const_before_%d.csv", idx);
        save_const_csv(fn, syms_before, (ns_before < 1024) ? ns_before : 1024);
        snprintf(fn, sizeof(fn), "const_costas_%d.csv", idx);
        save_const_csv(fn, syms_costas, (ns_before < 1024) ? ns_before : 1024);
        snprintf(fn, sizeof(fn), "const_preamble_%d.csv", idx);
        save_const_csv(fn, syms_preamble, (ns_before < 1024) ? ns_before : 1024);
    }
}

// ============================================================
// main
// ============================================================
int main(void)
{
    SoapySDRKwargs args = {};
    SoapySDRKwargs_set(&args, "driver", "plutosdr");
    SoapySDRKwargs_set(&args, "uri", "usb:1.16.5");
    SoapySDRDevice* sdr = SoapySDRDevice_make(&args);
    SoapySDRKwargs_clear(&args);

    if (!sdr) {
        printf("SoapySDRDevice_make fail: %s\n", SoapySDRDevice_lastError());
        return EXIT_FAILURE;
    }

    if (SoapySDRDevice_setSampleRate(sdr, SOAPY_SDR_RX, 0, SAMP_RATE) != 0)
        printf("setSampleRate RX fail: %s\n", SoapySDRDevice_lastError());
    if (SoapySDRDevice_setFrequency(sdr, SOAPY_SDR_RX, 0, 800e6, NULL) != 0)
        printf("setFrequency RX fail: %s\n", SoapySDRDevice_lastError());
    if (SoapySDRDevice_setGain(sdr, SOAPY_SDR_RX, 0, 30.0) != 0)
        printf("setGain RX fail: %s\n", SoapySDRDevice_lastError());

    size_t channels[] = {0};
    SoapySDRStream* rxStream = SoapySDRDevice_setupStream(
        sdr, SOAPY_SDR_RX, SOAPY_SDR_CS16, channels, 1, NULL);
    if (!rxStream) {
        printf("setupStream fail: %s\n", SoapySDRDevice_lastError());
        SoapySDRDevice_unmake(sdr);
        return EXIT_FAILURE;
    }

    size_t rx_mtu = SoapySDRDevice_getStreamMTU(sdr, rxStream);
    int16_t* rx_buffer = (int16_t*)malloc(2 * rx_mtu * sizeof(int16_t));
    if (!rx_buffer) {
        SoapySDRDevice_closeStream(sdr, rxStream);
        SoapySDRDevice_unmake(sdr);
        return EXIT_FAILURE;
    }

    SoapySDRDevice_activateStream(sdr, rxStream, 0, 0, 0);

    float rrc_taps[TAPS];
    make_rrc_taps(rrc_taps, TAPS);

    CostasLoop costas;
    costas_init(&costas);

    printf("Start RX DSP (60 sec). CSV saved for first 5 signal blocks.\n");
    printf("Power threshold: %.1f dBFS\n",
           10.0f * log10f(POWER_THRESHOLD));
    printf("Symbol sync: global phase, metric |I|*|Q|\n");
    printf("DC removal: enabled\n");
    printf("Frequency correction: Costas (4th power) + Preamble estimate\n");
    printf("Preamble: %d symbols x 2 = %d symbols\n",
           PREAMBLE_SYMBOLS, PREAMBLE_SYMBOLS * 2);

    time_t start = time(NULL);
    int block_index = 0;
    int signal_blocks = 0;
    const long timeoutUs = 200000;

    while (time(NULL) - start < 60)
    {
        void* rx_buffs[] = { rx_buffer };
        int flags = 0;
        int sr = SoapySDRDevice_readStream(sdr, rxStream, rx_buffs, rx_mtu,
                                           &flags, NULL, timeoutUs);
        if (sr <= 0) continue;
        if (flags != 0 && flags != SOAPY_SDR_HAS_TIME) continue;

        process_block(rx_buffer, sr, rrc_taps, &costas, block_index,
                      &signal_blocks, /*save_csv=*/1);
        block_index++;
    }

    printf("\nRX DSP complete. Total blocks: %d, signal blocks: %d\n",
           block_index, signal_blocks);
    printf("Final global best_phase: %d/%d\n", g_best_phase, UPSAMPLE);
    printf("Final eps_preamble: %.6f (f_o ≈ %.1f Гц)\n",
           g_eps_preamble, g_eps_preamble * SYMBOL_RATE);

    SoapySDRDevice_deactivateStream(sdr, rxStream, 0, 0);
    SoapySDRDevice_closeStream(sdr, rxStream);
    SoapySDRDevice_unmake(sdr);
    free(rx_buffer);
    return EXIT_SUCCESS;
}
