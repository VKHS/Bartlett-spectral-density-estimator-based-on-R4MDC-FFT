# ECG excerpt used by experiment E5

`mitdb_208_mlii.npz` holds five minutes of a real electrocardiogram.

| Key | Content |
|---|---|
| `adc` | 108 000 ADC codes, `uint16`, 11-bit range 0 … 2047 |
| `fs_hz` | sampling rate, 360 Hz |
| `adc_zero` | code of 0 mV, 1024 |
| `adu_per_mv` | gain, 200 codes per mV |

**Source.** MIT-BIH Arrhythmia Database, record 208, lead MLII, 19:35 to 24:35, published on
[PhysioNet](https://physionet.org/content/mitdb/1.0.0/). The excerpt is the one that SciPy distributes as
`scipy.datasets.electrocardiogram`; the ADC codes are unchanged, only the container is new.

**Licence.** The data keep their own licence, the
[Open Data Commons Attribution License v1.0](https://physionet.org/content/mitdb/view-license/1.0.0/);
the MIT licence of this repository does not cover them.

**Please cite** when you use the data:

- G. B. Moody and R. G. Mark, "The impact of the MIT-BIH Arrhythmia Database", *IEEE Engineering in Medicine and Biology*,
  vol. 20, no. 3, pp. 45–50, 2001. Data set: [doi:10.13026/C2F305](https://doi.org/10.13026/C2F305)
- A. L. Goldberger et al., "PhysioBank, PhysioToolkit, and PhysioNet: components of a new research resource for complex
  physiologic signals", *Circulation*, vol. 101, no. 23, pp. e215–e220, 2000.
  [doi:10.1161/01.CIR.101.23.e215](https://doi.org/10.1161/01.CIR.101.23.e215)
