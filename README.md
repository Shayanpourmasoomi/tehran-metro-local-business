# Do Metro Expansions Change Local Economic Activity? Satellite and Tax Evidence from Tehran

**Shayan Pourmasoomi** and **Saeed Tajrishy**
Graduate School of Management and Economics, Sharif University of Technology

Do new metro stations help the businesses around them in a city that already has a large metro network? Between 2015 and 2024 Tehran opened 61 stations beside the 78 that were already running. This project follows the tax returns of all individual business taxpayers in the city. It takes the businesses that were on file before a station opened and asks whether more of them are still filing in the years that follow than in similar places that got no station.

More of them are. Within one kilometer of a new station the number of established businesses still filing is 3.9 percent higher, on average over the opening year and the next five. The gap opens slowly, from about one percent in the first year to six percent after four. Straight lines between the terminals and interchanges of the network, used as an instrument for the real route, lead to the same conclusion. The gain is visible among small businesses run by individuals, in the center and on the periphery alike. For registered companies the evidence is weak, there is no measurable change in the total number of businesses, and night light around the same stations shows no reaction.

![Established businesses still filing, by year since the station opened](figures/fig3_main_path.png)

*Established businesses still filing within one kilometer of a new station, compared with never served places of the same district, by year since the opening, with 95 percent confidence intervals. The numbers at the bottom are the served cells observed in each year.*

## Main estimates

| Percent, standard errors in parentheses | Station within 1 km | Station within 1.5 km |
|---|---|---|
| Established businesses still filing | 3.9 (1.2) | 4.1 (1.0) |
| Established businesses not closed for good in the tax registry | 3.2 (1.1) | 3.4 (1.0) |
| Established businesses, straight lines as an instrument | 6.1 (2.6) | 4.2 (2.1) |
| All individual filers | 0.1 (1.8) | -0.4 (1.6) |
| Registered companies, stations opened from 2018 | 4.7 (2.1) | 4.1 (2.2) |
| Registered companies, straight lines as an instrument | 1.6 (2.1) | 2.1 (2.2) |
| Night light, NOAA, equally bright places | 0.2 (1.1) | -0.3 (1.1) |
| Night light, NASA, equally bright places | -0.8 (1.0) | -1.0 (1.0) |

The unit is a cell of 500 meters. Stations that open in the same year are compared with never served cells of the same municipal district and year, following Callaway and Sant'Anna (2021), and the effects are averaged over the opening year and the next five. The rows with the instrument average over all years after the line opened. Standard errors come from a cluster bootstrap by station catchment. All other estimates, with their specification, are in `results/` and `tables/`.

![New stations and the places they serve](figures/fig1_map.png)

## The paper

The [draft of November 2026 (PDF)](paper/Pourmasoomi_Tajrishy_2026_Metro_Expansions_Tehran.pdf) is in `paper/`, and its text is being revised. The code, estimates, tables and figures in the other folders belong to the revision of December 2026 and differ from that draft in four ways. The list of stations has been completed and corrected. The main distance to a station is one kilometer, with one and a half kilometers as a check. The returns of registered companies, quarterly value added tax returns and payroll lists have been added. Night light has been rebuilt from the NOAA yearly composites and from NASA's Black Marble. The repository as it stood with the draft, including the code behind it, [can be opened here](https://github.com/Shayanpourmasoomi/tehran-metro-local-business/tree/d34389da97ba90b90c980aee997731a9b2504713).

## Contents

| Folder | Contents |
|---|---|
| `code/` | All programs, numbered in the order in which they run |
| `data/` | Public inputs: grid, stations, straight lines, night light, starting conditions ([guide to the columns](data/README.md)) |
| `results/` | Every estimate, one file per topic (CSV) |
| `tables/` | The tables, written by `code/tables.py` from the files in `results/` (LaTeX) |
| `figures/` | The figures, drawn by `code/figures.py` from the files in `results/` and `data/` (PNG and PDF) |
| `paper/` | The draft of November 2026 and its LaTeX source |

| Program | What it does | Tables and figures |
|---|---|---|
| `01_build_panels.py` | From the tax records to counts of businesses by cell, base year and year | |
| `02_descriptives.py` | Network, number of filers, starting conditions, raw shares still filing | `tab1`, `tabA1`, `fig1`, `fig2`, `figA1` |
| `03_main_results.py` | Main estimates, yearly paths, openings dated too early | `tab2`, `tabB1`, `tabB4`, `tabB8`, `fig3`, `figA2` |
| `04_robustness.py` | Other comparison cells, controls, lines and opening years | `tabB2`, `tabB3`, `fig4` |
| `05_instrument.py` | Straight lines as an instrument, shifted lines, distance version | `tab3`, `tabB5`, `fig5` |
| `06_who_gains.py` | Small and larger businesses, center and periphery, earlier network | `tab4`, `tabB10`, `figA2` |
| `07_companies.py` | Registered companies, and all businesses together | `tab5`, `tabB6`, `figA2` |
| `08_night_lights.py` | Night light from two satellite products | `tab6`, `tabB9`, `fig6` |
| `09_business_level.py` | Sales, rent, payroll and yearly turnover, business by business | `tabB7` |
| `10_chance_tests.py` | The whole network put down somewhere else, 1,000 times | `figA3` |

`estimators.py` holds the estimators: the staggered comparison with district averages estimated again in every bootstrap draw, the doubly robust version with controls, the nearest never served cells, the Wald ratio for the straight lines and the distance version of the instrument. `inputs.py` decides which cells are served, when, and by which station.

## Running the code

The programs need Python 3.11 or later and the packages in `requirements.txt`. `tables.py` and `figures.py` run with the files in this repository, except for the map of the sample, which is left out without the cell panels. The numbered programs need the tax records described below. With these in place, `bash code/run_all.sh` rebuilds everything in less than ten minutes.

## Data availability

The tax records are confidential administrative data. They are not included here, neither as individual records nor as the counts by cell that are built from them. The programs read them from the folders named in the environment variables `TAX_RECORDS` and `TAX_PANELS`. All other inputs are public and are in `data/`.

## Citation

```
Pourmasoomi, Shayan, and Saeed Tajrishy. 2026. "Do Metro Expansions Change Local Economic
Activity? Satellite and Tax Evidence from Tehran." Working paper, Sharif University of Technology.
```

This is work in progress and the results may change. Contact: shayan.masoomi77@sharif.edu
