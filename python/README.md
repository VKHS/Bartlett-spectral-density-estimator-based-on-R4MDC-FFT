# bartlett-r4mdc

Bit-accurate Python model of a streaming Bartlett power-spectral-density estimator on a radix-4 multi-path delay
commutator (R4MDC) FFT. It computes the same integers as the Verilog RTL and the HLS kernel of the repository
[VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT](https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT).

```bash
pip install "git+https://github.com/VKHS/Bartlett-spectral-density-estimator-based-on-R4MDC-FFT.git#subdirectory=python"
```

```python
import numpy as np
from bartlett_r4mdc import hardware_psd

fs = 1000.0
t = np.arange(40960) / fs
x = 0.5 * np.sin(2 * np.pi * 120 * t) + 0.01 * np.random.default_rng(0).normal(size=t.size)
f, pxx = hardware_psd(x, fs, nperseg=64, w=12)      # like scipy.signal.welch, but with 12-bit hardware
print(f[np.argmax(pxx)])                            # 125.0 (bins are 15.6 Hz wide)
```
