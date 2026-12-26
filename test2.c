#include <SoapySDR/Device.h>
#include <SoapySDR/Formats.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <time.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define SYMBOL_RATE  100000.0
#define SAMP_RATE    1000000.0
#define UPSAMPLE     (int)(SAMP_RATE / SYMBOL_RATE)   // 10
#define SPAN         8
#define TAPS         (SPAN * UPSAMPLE)                 // 80
#define IF_FREQ      0.0                               // baseband
#define REPEAT_COUNT 1000                              // ~560 мс на одну посылку
#define TX_DURATION_S 55

// Преамбула: два одинаковых блока QPSK-символов
#define PREAMBLE_SYMBOLS 64

typedef struct { float i, q; } complex_float_t;

int main(void)
{
    // ============================================================
    // 1. Текст -> биты -> QPSK символы
    // ============================================================
    const char *msg = "hello world!";
    size_t msg_len = strlen(msg);
    size_t num_bits = msg_len * 8;
    uint8_t *bits = (uint8_t *)malloc(num_bits);
    if (!bits) { printf("malloc bits fail\n"); return EXIT_FAILURE; }

    for (size_t i = 0; i < msg_len; i++)
        for (int b = 0; b < 8; b++)
            bits[i * 8 + b] = (msg[i] >> (7 - b)) & 1;

    size_t num_symbols = num_bits / 2;

    // ============================================================
    // 1.5. Формируем символы: ПРЕАМБУЛА (2 блока) + ДАННЫЕ
    // ============================================================
    size_t total_symbols = PREAMBLE_SYMBOLS * 2 + num_symbols;
    complex_float_t *symbols = (complex_float_t *)malloc(total_symbols * sizeof(complex_float_t));
    if (!symbols) { printf("malloc symbols fail\n"); free(bits); return EXIT_FAILURE; }

    // Преамбула: два одинаковых блока по PREAMBLE_SYMBOLS символов
    // Используем псевдослучайную последовательность (фиксированную)
    for (size_t i = 0; i < PREAMBLE_SYMBOLS; i++) {
        // Простая псевдослучайная последовательность QPSK
        int b1 = (i * 7 + 3) & 1;
        int b2 = (i * 11 + 5) & 1;
        float I = (b1 == 0) ?  1.0f : -1.0f;
        float Q = (b2 == 0) ?  1.0f : -1.0f;
        symbols[i].i = I;  symbols[i].q = Q;                           // блок 1
        symbols[PREAMBLE_SYMBOLS + i].i = I;  symbols[PREAMBLE_SYMBOLS + i].q = Q; // блок 2
    }

    // Данные
    for (size_t i = 0; i < num_symbols; i++) {
        uint8_t b1 = bits[2 * i];
        uint8_t b2 = bits[2 * i + 1];
        symbols[PREAMBLE_SYMBOLS * 2 + i].i = (b1 == 0) ?  1.0f : -1.0f;
        symbols[PREAMBLE_SYMBOLS * 2 + i].q = (b2 == 0) ?  1.0f : -1.0f;
    }

    // ============================================================
    // 2. Апсемплинг
    // ============================================================
    size_t upsampled_len = total_symbols * UPSAMPLE;
    complex_float_t *upsampled = (complex_float_t *)calloc(upsampled_len, sizeof(complex_float_t));
    if (!upsampled) { printf("calloc upsampled fail\n"); return EXIT_FAILURE; }
    for (size_t i = 0; i < total_symbols; i++)
        upsampled[i * UPSAMPLE] = symbols[i];

    // ============================================================
    // 3. RRC фильтр
    // ============================================================
    float *taps = (float *)malloc(TAPS * sizeof(float));
    if (!taps) { printf("malloc taps fail\n"); return EXIT_FAILURE; }
    float alpha = 0.35f;
    float sum_taps = 0.0f;
    for (int i = 0; i < TAPS; i++) {
        float t = (float)(i - TAPS / 2) / UPSAMPLE;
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
        sum_taps += v;
    }
    for (int i = 0; i < TAPS; i++) taps[i] /= sum_taps;

    // Свёртка
    size_t total_samples = upsampled_len + TAPS;
    complex_float_t *tx_baseband = (complex_float_t *)calloc(total_samples, sizeof(complex_float_t));
    if (!tx_baseband) { printf("calloc tx_baseband fail\n"); return EXIT_FAILURE; }
    for (size_t i = 0; i < upsampled_len; i++) {
        if (upsampled[i].i == 0.0f && upsampled[i].q == 0.0f) continue;
        for (int j = 0; j < TAPS; j++) {
            tx_baseband[i + j].i += upsampled[i].i * taps[j];
            tx_baseband[i + j].q += upsampled[i].q * taps[j];
        }
    }

    // ============================================================
    // 4. Перевод в CS16 (baseband, без сдвига)
    // ============================================================
    int16_t *tx_cs16 = (int16_t *)malloc(2 * total_samples * sizeof(int16_t));
    if (!tx_cs16) { printf("malloc tx_cs16 fail\n"); return EXIT_FAILURE; }

    float max_amplitude = 0.0f;
    for (size_t i = 0; i < total_samples; i++) {
        if (fabsf(tx_baseband[i].i) > max_amplitude) max_amplitude = fabsf(tx_baseband[i].i);
        if (fabsf(tx_baseband[i].q) > max_amplitude) max_amplitude = fabsf(tx_baseband[i].q);
    }
    float scale = 20000.0f / (max_amplitude > 0 ? max_amplitude : 1.0f);

    for (size_t i = 0; i < total_samples; i++) {
        tx_cs16[2 * i]     = (int16_t)(tx_baseband[i].i * scale);
        tx_cs16[2 * i + 1] = (int16_t)(tx_baseband[i].q * scale);
    }

    // ============================================================
    // 5. Длинная посылка
    // ============================================================
    size_t long_len = total_samples * REPEAT_COUNT;
    int16_t *tx_long = (int16_t *)malloc(2 * long_len * sizeof(int16_t));
    if (!tx_long) { printf("malloc tx_long fail\n"); return EXIT_FAILURE; }

    for (int r = 0; r < REPEAT_COUNT; r++) {
        memcpy(&tx_long[2 * (size_t)r * total_samples],
               tx_cs16,
               2 * total_samples * sizeof(int16_t));
    }
    printf("Одна посылка: %zu сэмплов (%.2f мс).\n",
           long_len, 1000.0 * long_len / SAMP_RATE);
    printf("Преамбула: %d символов × 2 блока = %d символов\n",
           PREAMBLE_SYMBOLS, PREAMBLE_SYMBOLS * 2);
    printf("Данные: %zu символов\n", num_symbols);

    // ============================================================
    // 6. Открытие TX
    // ============================================================
    SoapySDRKwargs args_tx = {};
    SoapySDRKwargs_set(&args_tx, "driver", "plutosdr");
    SoapySDRKwargs_set(&args_tx, "uri", "usb:1.17.5");
    SoapySDRDevice *sdr_tx = SoapySDRDevice_make(&args_tx);
    SoapySDRKwargs_clear(&args_tx);

    if (!sdr_tx) {
        printf("SoapySDRDevice_make (TX) fail: %s\n", SoapySDRDevice_lastError());
        return EXIT_FAILURE;
    }

    if (SoapySDRDevice_setSampleRate(sdr_tx, SOAPY_SDR_TX, 0, SAMP_RATE) != 0)
        printf("setSampleRate TX fail: %s\n", SoapySDRDevice_lastError());
    if (SoapySDRDevice_setFrequency(sdr_tx, SOAPY_SDR_TX, 0, 800e6, NULL) != 0)
        printf("setFrequency TX fail: %s\n", SoapySDRDevice_lastError());
    if (SoapySDRDevice_setGain(sdr_tx, SOAPY_SDR_TX, 0, -10.0) != 0)
        printf("setGain TX fail: %s\n", SoapySDRDevice_lastError());

    size_t tx_channels[] = {0};
    SoapySDRStream *txStream = SoapySDRDevice_setupStream(
        sdr_tx, SOAPY_SDR_TX, SOAPY_SDR_CS16, tx_channels, 1, NULL);
    if (!txStream) {
        printf("setupStream tx fail: %s\n", SoapySDRDevice_lastError());
        SoapySDRDevice_unmake(sdr_tx);
        return EXIT_FAILURE;
    }

    SoapySDRDevice_activateStream(sdr_tx, txStream, 0, 0, 0);
    printf("Начинаем передачу (%d сек)...\n", TX_DURATION_S);

    size_t tx_mtu = SoapySDRDevice_getStreamMTU(sdr_tx, txStream);
    time_t tx_start = time(NULL);
    int cycle = 0;
    size_t total_sent = 0;

    while (time(NULL) - tx_start < TX_DURATION_S) {
        size_t offset = 0;
        while (offset < long_len) {
            size_t chunk = long_len - offset;
            if (chunk > tx_mtu) chunk = tx_mtu;
            void *buffs[] = { &tx_long[2 * offset] };
            int flags = 0;
            int ret = SoapySDRDevice_writeStream(sdr_tx, txStream,
                                                 (const void * const *)buffs,
                                                 chunk, &flags, 0, 1000000);
            if (ret < 0) { printf("Ошибка записи TX: %i\n", ret); break; }
            offset += ret;
            total_sent += ret;
        }
        cycle++;
        if (cycle % 10 == 0)
            printf("Цикл %d, всего передано %zu сэмплов\n", cycle, total_sent);
    }
    printf("Передача завершена, циклов: %d, всего сэмплов: %zu\n",
           cycle, total_sent);

    SoapySDRDevice_deactivateStream(sdr_tx, txStream, 0, 0);
    SoapySDRDevice_closeStream(sdr_tx, txStream);
    SoapySDRDevice_unmake(sdr_tx);

    free(bits);
    free(symbols);
    free(upsampled);
    free(taps);
    free(tx_baseband);
    free(tx_cs16);
    free(tx_long);

    printf("Передача 'hello world!' (×%d, %d сек) завершена!\n",
           REPEAT_COUNT, TX_DURATION_S);
    return EXIT_SUCCESS;
}
