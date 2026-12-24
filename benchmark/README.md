# A benchmark for ways of judging maps

Maps are made from stations and used at places without stations. Many ways exist to say how wrong they are there. Most have been compared on simulated maps, because the truth is seldom known for real ones. Here it is known: 278 times, a map of yearly rain is made from the stations of one year, and checked where stations opened in the next three years. That gives 35,478 places in 15 countries.

| File | What it holds |
| --- | --- |
| `rain.csv.gz` | Wave, station, new (1) or old (0), and the rain as ln(mm in the year + 10) |
| `stations.csv.gz` | Station number, GHCN-Daily id, latitude, longitude, height |
| `waves.csv` | Network, last year of the old stations, year of the rain, and the variogram of the study's map |
| `places.csv.gz`, `weather.csv.gz` | 25 predictors that no rain gauge has touched, for the 143 waves since 1956: terrain, sea, climate, greenness and the weather of the year |
| `score.py` | Scores any method. A method is one function |
| `build.py` | How the files were made |

## Score your method

```python
from score import score, left_out

def leave_one_out(old, new, predict):      # old stations with their rain, places of the new ones, and the map
    return left_out(old, 1).mean()         # the mean absolute error that you promise at the new places

print(score(leave_one_out))                # or score(leave_one_out, places="remote")
```

To judge another map, give it to `score(method, predict=my_map)`. It gets the old stations with their rain, and the new places, and returns the rain there. With `predictors=True` both tables also hold the 25 predictors, and `score.forest` is a map made from them.

`python benchmark/score.py` scores four common methods in about a minute. Gap between promise and real error in percent, with 99% intervals:

| Method | All new stations | The most remote ones |
| --- | --- | --- |
| Leave one out | −4.0 (−10.2 to 2.7), right within 10% | −28.9 (−43.2 to −11.1), too hopeful |
| Leave three out | 9.0 (2.1 to 16.2), too gloomy | −20.6 (−35.4 to −2.5), too hopeful |
| Ten random folds | −2.6 (−8.9 to 4.2), right within 10% | −27.9 (−42.4 to −9.8), too hopeful |
| Ten folds of 200 km squares | 31.5 (14.2 to 51.3), too gloomy | −2.1 (−18.6 to 17.7), unclear |

A method that is right in both columns is worth telling people about. The methods in the study that come closest are in `results/exploratory_rules.csv`.

Two rules keep the comparison fair. A method may use the places of the new stations, but not their rain: `score` never passes it on. And the truth has been public since December 2026, so a method that was tuned on it proves nothing here. Say what you tuned, and on which waves.

The definitions of waves, new stations and averages are in [PREREGISTRATION.md](../PREREGISTRATION.md). The rain comes from NOAA's GHCN-Daily (Menne et al. 2012, doi 10.7289/V5D21VHZ), read on 23 December 2026. The predictors come from Terrain Tiles on AWS (Mapzen, Tilezen; SRTM, GMTED2010, ETOPO1 and national data), ERA5 (Copernicus Climate Change Service; Hersbach et al. 2020) through WeatherBench 2 (Rasp et al. 2024), the NOAA climate data record of AVHRR NDVI (doi 10.7289/V5ZG6QH9) and the NCEP/NCAR reanalysis 1 (NOAA PSL; Kalnay et al. 1996). How they were worked out is in [environment/predictors.py](../environment/predictors.py).
