# Do Metro Expansions Change Local Economic Activity? Satellite and Tax Evidence from Tehran

**Shayan Pourmasoomi** and **Saeed Tajrishy**
Graduate School of Management and Economics, Sharif University of Technology

*Draft, November 2026.* [Read the paper (PDF)](paper/Pourmasoomi_Tajrishy_2026_Metro_Expansions_Tehran.pdf)

## Abstract

This paper examines whether new metro stations affect local business activity in a city that already has a large metro network. We study Tehran, where 49 new stations opened between 2015 and 2025 while 77 stations were already in operation. We use the tax records of all individual business taxpayers in the city. Like many administrative records in the region, they have no registration dates, and a registration campaign in 2021 added many new filers. For each opening, we therefore follow the businesses that were already filing before the station opened, and we compare how many of them continue to file near the new stations and in areas without a station. With a staggered difference-in-differences design, we find that new stations increase the number of these businesses that are still filing by 4.5 log points on average over the first nine years. Before the opening, treated and control areas follow the same path. After the opening, the effect grows gradually, and six years later it is 7.4 log points, about seven more established businesses in each treated cell. The total number of filers, which mixes these businesses with later registrations, shows no effect. An instrument based on straight lines between the end points and interchange stations of the metro lines also gives a positive effect. Night lights around the same stations do not show a stable effect. Our results suggest that in a mature network the benefit of new stations for local businesses appears slowly, so evaluations of the first years after opening can miss it. They also show that administrative data can measure this benefit where night lights cannot.

**JEL:** R41, R12, O18, H54

## Main result

![Event study: incumbent businesses still filing](figures/fig01_event_study_present_before_opening.png)

Coefficients and 95 percent confidence intervals from the staggered difference-in-differences design of Callaway and Sant'Anna (2021). The outcome is the log number of businesses that were filing before the opening and still file in each year, in 500-meter cells within 1.5 km of a new station, compared with never-treated cells in the same district.

## What is in this repository

| Folder | Contents |
|---|---|
| `paper/` | The paper (PDF) and its LaTeX source, tables and figures |
| `analysis/` | Estimation code: treatment assignment, the staggered estimator, event studies, robustness checks, the instrument and the sensitivity analysis |
| `checks/` | Additional checks added while writing the paper (pre-trend windows, night-light comparisons, leave-one-line-out, distance rings) |
| `tables/` | Scripts that build every table of the paper from the result files, and the paper figures |
| `results/` | The estimates used in the paper (CSV), one file per program |
| `data/` | Public inputs: the 500-meter grid, metro stations, VIIRS night lights and baseline covariates |
| `figures/` | Figures used in this page |

The estimator (`analysis/csdid.py`) is a self-contained Python implementation of Callaway and Sant'Anna (2021), with a multiplier bootstrap clustered by cell and a wild cluster bootstrap by station catchment.

## Reproducing the results

Requirements: Python 3 with `pandas`, `numpy`, `scipy`, `geopandas`, `shapely` and `matplotlib`, and a LaTeX distribution for the paper.

1. Estimation: run `analysis/run_all.sh` from the `analysis/` folder. The scripts in `checks/` are run from the same folder with `PYTHONPATH=.`.
2. Tables: `python3 tables/gen_tables.py` reads `results/` and writes the tables to `paper/latex/`. No number in the tables is typed by hand.
3. Paper: `bash paper/latex/run.sh` builds the version without the instrument (`paper_noiv.pdf`) and the version with it (`paper_iv.pdf`).

Steps 2 and 3 run with the files in this repository. Step 1 also needs the tax panels described below.

## Data availability

The business tax records are confidential administrative data and are not included here, neither as individual records nor as the cell-level counts built from them (the `panel/` folder that the estimation code reads). All other inputs are public and included in `data/`: the grid, the station list with opening years, VIIRS monthly cloud-free composites (2013 to 2025), GHS-POP population and MODIS vegetation index.

## Citation

```
Pourmasoomi, Shayan, and Saeed Tajrishy. 2026. "Do Metro Expansions Change Local Economic
Activity? Satellite and Tax Evidence from Tehran." Working paper, Sharif University of Technology.
```

This is a draft and the results may change. Contact: shayan.masoomi77@sharif.edu
