# Do Metro Expansions Change Local Economic Activity? Satellite and Tax Evidence from Tehran

**Shayan Pourmasoomi** and **Saeed Tajrishy**
Graduate School of Management and Economics, Sharif University of Technology

*Working paper, December 2026.* [Read the paper (PDF)](paper/Pourmasoomi_Tajrishy_2026_Metro_Expansions_Tehran.pdf)

## Abstract

This paper studies what happens to existing businesses when a metro station opens nearby. Between 2015 and 2024 Tehran opened 57 stations inside the city, beside the 70 it already had. We use the tax returns of all individual business taxpayers in the city, most of them small, and follow those who had filed before a station opened. Over the opening year and the next five, the number of them still filing is on average 3.9 percent higher within one kilometer of a new station than in parts of the same district with no station nearby. The difference is about one percent in the opening year and six percent four years later. When we use straight lines between terminals and interchange stations as an instrument for the route, the estimates are similar but less precise, between 3.5 and 4.9 percent. The effect is similar in the center and in the outer districts. We find no clear effect for registered companies and cannot detect a change in the total number of taxpayers. Night lights, which are often used where business records are missing, do not pick up the effect. An evaluation carried out in the first year or two, or one based on night lights alone, would miss much of it.

**JEL:** R41, R12, O18, H54, L26

## Main result

![Established businesses still filing, by year since the station opened](figures/fig3_main_path.png)

*Established businesses still filing within one kilometer of a new station, compared with never served places of the same district, by year since the opening, with 95 percent confidence intervals. The numbers at the bottom are the served cells observed in each year.*

## Main estimates

| Percent, standard errors in parentheses | Station within 1 km | Station within 1.5 km |
|---|---|---|
| Established businesses still filing | 3.9 (1.2) | 4.1 (1.0) |
| Established businesses not closed for good in the tax registry | 3.2 (1.1) | 3.4 (1.0) |
| Established businesses, straight lines as an instrument | 4.9 (2.5) | 3.5 (2.2) |
| All individual filers | 0.1 (1.8) | -0.4 (1.6) |
| Registered companies, stations opened from 2018 | 4.7 (2.1) | 4.1 (2.2) |
| Registered companies, straight lines as an instrument | 1.5 (2.0) | 2.6 (2.1) |
| Night light, NOAA, equally bright places | 0.2 (1.1) | -0.3 (1.1) |
| Night light, NASA, equally bright places | -0.8 (1.0) | -1.0 (1.0) |

The unit is a cell of 500 meters. Stations that open in the same year are compared with never served cells of the same municipal district and year, following Callaway and Sant'Anna (2021), and the effects are averaged over the opening year and the next five. The rows with the instrument average over all years after the line opened, and what they show comes mostly from Line 3 (`tables/tabB5_instrument.tex`). Standard errors come from a cluster bootstrap by station catchment. All other estimates, with their specification, are in `results/` and `tables/`.

![New stations and the places they serve](figures/fig1_map.png)

## The paper

The [paper (PDF)](paper/Pourmasoomi_Tajrishy_2026_Metro_Expansions_Tehran.pdf) and its LaTeX source are in `paper/`. This version of December 2026 replaces the draft of November 2026. It uses a completed and corrected list of stations, a main distance of one kilometer, the returns of registered companies, quarterly value added tax returns and payroll lists, and night light from the NOAA yearly composites and NASA's Black Marble. The November draft, with the code behind it, [can be opened here](https://github.com/Shayanpourmasoomi/tehran-metro-local-business/tree/d34389da97ba90b90c980aee997731a9b2504713).

## Contents

| Folder | Contents |
|---|---|
| `code/` | All programs, numbered in the order in which they run |
| `data/` | Public inputs: grid, stations, straight lines, night light, starting conditions ([guide to the columns](data/README.md)) |
| `results/` | Every estimate, one file per topic (CSV) |
| `tables/` | The tables, written by `code/tables.py` from the files in `results/` (LaTeX) |
| `figures/` | The figures, drawn by `code/figures.py` from the files in `results/` and `data/` (PNG and PDF) |
| `paper/` | The paper (PDF) and its LaTeX source |

| Program | What it does | Tables and figures |
|---|---|---|
| `01_build_panels.py` | From the tax records to counts of businesses by cell, base year and year | |
| `02_descriptives.py` | Network, number of filers, starting conditions, raw shares still filing | `tab1`, `tabA1`, `tabA2`, `fig1`, `fig2`, `figA1` |
| `03_main_results.py` | Main estimates, yearly paths, openings dated too early | `tab2`, `tabB1`, `tabB4`, `tabB8`, `fig3`, `figA2` |
| `04_robustness.py` | Other comparison cells, controls, lines and opening years | `tabB2`, `tabB3`, `fig4` |
| `05_instrument.py` | Straight lines as an instrument, line by line, other ways to draw the lines, shifted lines, distance version | `tab3`, `tabB5`, `fig5` |
| `06_who_gains.py` | Small and larger businesses, center and periphery, earlier network | `tab4`, `tabB10`, `figA2` |
| `07_companies.py` | Registered companies, and all businesses together | `tab5`, `tabB6`, `figA2` |
| `08_night_lights.py` | Night light from two satellite products | `tab6`, `tabB9`, `fig6` |
| `09_business_level.py` | Sales, rent, payroll and yearly turnover, business by business | `tabB7` |
| `10_chance_tests.py` | The whole network put down somewhere else, 1,000 times | `figA3` |
| `11_further_checks.py` | Distance in rings, other years and dates, errors by municipal district, differences before the opening carried on | `tabB11`, `tabB12` |
| `12_planned_lines.py` | Places on the planned Lines 8 to 11, not open yet, as the comparison group | `tabB13`, `figA4` |

`estimators.py` holds the estimators: the staggered comparison with district averages estimated again in every bootstrap draw, the doubly robust version with controls, the nearest never served cells, the Wald ratio for the straight lines and the distance version of the instrument. `inputs.py` decides which cells are served, when, and by which station.

## Running the code

The programs need Python 3.11 or later and the packages in `requirements.txt`. `tables.py` and `figures.py` run with the files in this repository, except for the map of the sample, which is left out without the cell panels. The numbered programs need the tax records described below. With these in place, `bash code/run_all.sh` rebuilds everything in less than ten minutes. `bash paper/latex/run.sh` then takes the new tables and figures and builds the paper.

## Data availability

The tax records are confidential administrative data. They are not included here, neither as individual records nor as the counts by cell that are built from them. The programs read them from the folders named in the environment variables `TAX_RECORDS` and `TAX_PANELS`. All other inputs are public and are in `data/`.

## Citation

```
Pourmasoomi, Shayan, and Saeed Tajrishy. 2026. "Do Metro Expansions Change Local Economic
Activity? Satellite and Tax Evidence from Tehran." Working paper, Sharif University of Technology.
```

This is work in progress and the results may change. Contact: shayan.masoomi77@sharif.edu
