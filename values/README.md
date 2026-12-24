# The yearly values behind the study and its trials

NOAA updates its files every day. So that every result can be worked out again, the yearly values that were read on 23 and 24 December 2026 are kept here. Unpack them in the main folder of the repository:

```
tar -xJf values/yearly_rain_of_the_main_study.tar.xz
tar -xJf values/yearly_values_of_trials_1_and_2.tar.xz
tar -xJf values/yearly_rain_of_trial_3.tar.xz
```

| File | What it holds |
| --- | --- |
| `yearly_rain_of_the_main_study.tar.xz` | Yearly rain of every station in 42 years, 1900 to 2023: old stations in `data/totals`, new ones in `data/sealed` |
| `yearly_values_of_trials_1_and_2.tar.xz` | Yearly rain of 2024 and 2025 (`design/run_d/data`) and yearly mean temperature in the 42 years (`temperature/data`). The fourth trial uses the same temperatures |
| `yearly_rain_of_trial_3.tar.xz` | Yearly rain in the 14 years 1905, 1914, ..., 2022 (`clustered/data`) |

They are worked out from GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ). The columns are explained in `src/totals.py` and `temperature/src/totals.py`: tenths of a millimetre or degrees Celsius, and the days or months that are covered. The benchmark in [`benchmark/`](../benchmark/README.md) holds the rain of the main study in a simpler form.
