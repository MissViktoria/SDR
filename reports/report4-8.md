### Занятие 4-8. Две Adalm Pluto SDR: прямой (downlink) и обратный (uplink) каналы
#### Цель
* Организовать сквозной канал связи между двумя устройствами Adalm Pluto.
* Реализовать математическую операцию свертки сигнала с формирующим фильтром для передачи.
* Работа с буфером. Прием-передача сэмплов на 2 SDR. Передатчик.
* Реализовать захват сырых данных (I/Q) из эфира.
#### Краткое содержание
* Написана функция свертки базового сигнала с импульсной характеристикой фильтра для ограничения полосы частот.
* генератор битов -> QPSK -> upsampling -> свертка -> TX
* Реализован скрипт (`rx1.c`), который подключается к SDR, настраивает параметры (частота 800 МГц, усиление 30 дБ) и записывает поток входящих данных формата CS16 в файл `rxdata.pcm` в течение заданного времени. 

#### Результаты
Фрагмент приема и записи данных:
```c
int sr = SoapySDRDevice_readStream(
    sdr, rxStream, rx_buffs, rx_mtu, &flags, NULL, timeoutUs);

if (sr < 0) {
    continue;
}

if (sr > 0) {
    size_t written = fwrite(rx_buffer, sr * 2 * sizeof(int16_t), 1, file);
    if (written == 1) {
        buffers_written++;
    }
}
```
Функция свертки (`tx2.c`):
```c
complex_float_t *tx_baseband = (complex_float_t *)calloc(upsampled_len + TAPS, sizeof(complex_float_t));

for (size_t i = 0; i < upsampled_len; i++) {
    if (upsampled[i].i == 0.0 && upsampled[i].q == 0.0) continue;

    for (int j = 0; j < TAPS; j++) {
        tx_baseband[i + j].i += upsampled[i].i * taps[j];
        tx_baseband[i + j].q += upsampled[i].q * taps[j];
    }
}
```
Фрагмент переноса на ПЧ и масштабирования:
```c
float phase = 2.0 * M_PI * IF_FREQ * i / SAMP_RATE;
float shifted_i = tx_baseband[i].i * cos(phase) - tx_baseband[i].q * sin(phase);
float shifted_q = tx_baseband[i].i * sin(phase) + tx_baseband[i].q * cos(phase);
tx_cs16[2 * i]     = (int16_t)(shifted_i * scale);
tx_cs16[2 * i + 1] = (int16_t)(shifted_q * scale);
```
#### Визуализация .pcm
Файл rxdata.pcm весит 132МБ. 
Всего комплексных отсчетов: 34734080
``` python
import numpy as np
import matplotlib.pyplot as plt
import os
import sys

def plot_pcm_file(filename, sample_rate=None):
    if not os.path.exists(filename):
        return

    raw_data = np.fromfile(filename, dtype=np.int16)
    
    i_data = raw_data[0::2].astype(np.float32)
    q_data = raw_data[1::2].astype(np.float32)
    
    complex_data = i_data + 1j * q_data
    
    num_samples = len(complex_data)
    print(f"Всего комплексных отсчетов: {num_samples}")

    if sample_rate:
        time_axis = np.arange(num_samples) / sample_rate
        xlabel_text = 'Время (сек)'
    else:
        time_axis = np.arange(num_samples)
        xlabel_text = 'Отсчеты (samples)'

    fig, axs = plt.subplots(3, 1, figsize=(12, 10))
    fig.suptitle(f'Анализ принятого сигнала: {filename}', fontsize=16)

    axs[0].plot(time_axis, np.abs(complex_data), color='blue', linewidth=0.5)
    axs[0].set_title('Амплитуда сигнала (Модуль)')
    axs[0].set_ylabel('Амплитуда')
    axs[0].set_xlabel(xlabel_text)
    axs[0].grid(True, alpha=0.3)

    axs[1].plot(time_axis, complex_data.real, color='green', linewidth=0.5, label='I (In-phase)')
    axs[1].plot(time_axis, complex_data.imag, color='red', linewidth=0.5, alpha=0.7, label='Q (Quadrature)')
    axs[1].set_title('Синфазная (I) и квадратурная (Q) компоненты')
    axs[1].set_ylabel('Значение')
    axs[1].set_xlabel(xlabel_text)
    axs[1].legend(loc='upper right')
    axs[1].grid(True, alpha=0.3)

    axs[2].scatter(complex_data.real, complex_data.imag, s=1, alpha=0.5, color='purple')
    axs[2].set_title('Фазовое созвездие (I/Q)')
    axs[2].set_xlabel('I (In-phase)')
    axs[2].set_ylabel('Q (Quadrature)')
    axs[2].grid(True, alpha=0.3)
    axs[2].axis('equal')

    plt.tight_layout()
    plt.subplots_adjust(top=0.92)
    plt.show()

if __name__ == "__main__":
    filename = "rxdata.pcm"
    fs = 1e6 
    
    if len(sys.argv) > 1:
        filename = sys.argv[1]
    if len(sys.argv) > 2:
        fs = float(sys.argv[2])

    plot_pcm_file(filename, sample_rate=fs)

```
![Скриншот](<images/Pasted image 20261127133411.png>)

(Без оптимизаций приблизить этот шедевр не получилось). И как я поняла это не созвездие QPSK, а просто много много шума. 
![Скриншот 2](<images/Pasted image 20261127133515.png>)
Для оптимизации скрипт использует `np.memmap` для эффективного чтения без полной загрузки в оперативную память, поэтому для больших файлов скрипт автоматически применяет давнсемлинг для скорости отрисовки, сохраняя при этом общую структуру сигнала.
``` python
raw_data = np.memmap(filename, dtype=np.int16, mode='r', shape=(num_samples, 2))
```
![Скриншот 3](<images/Pasted image 20261127133732.png>)
