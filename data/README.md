# Guide to the data files

All files here are public. Coordinates `x` and `y` are in meters (UTM zone 39N, EPSG:32639). A cell is a square of 500 meters, and `grid_id` is its number.

## cells.csv, one row per cell (2,720)

| Column | Meaning | Source |
|---|---|---|
| `x`, `y` | Center of the cell | Grid |
| `district` | Municipal district that contains the center (1 to 22) | Municipality of Tehran |
| `km_to_centre` | Distance to Imam Khomeini Square in kilometers | Own calculation |
| `km_to_station_before_2015` | Distance to the nearest station opened before 2015 in kilometers | Own calculation |
| `people_landscan_2015` | People in the cell in 2015 | LandScan Global 2015 |
| `people_worldpop_2015` | People in the cell in 2015 | WorldPop, 2025 edition |
| `ndvi_2013_14` | Vegetation index, mean of 2013 and 2014 | MODIS |
| `built_share_2015` | Share of the cell that is built up in 2015 | Global Human Settlement Layer |

## stations.csv, one row per station (141, an interchange station is counted once)

| Column | Meaning |
|---|---|
| `station`, `station_fa` | Name in English and in Persian |
| `line`, `lines` | Line used in the analysis, and all lines that stop there |
| `lat`, `lon`, `x`, `y` | Position |
| `old` | 1 if opened before 2015 |
| `first_opening` | Date of the first opening |
| `in_operation_from` | Date from which the station was in lasting operation. It differs from the first opening only on Line 7, which closed on 30 October 2017 and came back in steps from July 2018 |
| `year_in_operation` | Year of that date |
| `in_city` | 1 if the station lies in one of the 2,720 cells of the city. The paper counts these: 70 opened before 2015 and 57 from 2015 to 2024 |
| `source` | For the stations opened from 2015 to 2024 in the city, the source against which the year of opening in the chronology of UrbanRail.Net was checked. For the others, the source of the date |

## straight_lines.csv, one row per segment (20)

The straight segments between the fixed points of Lines 3, 6 and 7, with their end points. The fixed points are the ends of each line and the stations that it shares with another line. Ayatollah Kashani is where the extension of Line 4 that is under construction meets Line 6, and Meydan-e San'at was the northern end of Line 7 until 2023. `year` is the year in which the line opened along that stretch. On the first three rows, where trains of Line 3 already ran before 2015, it is the year of the first new station.

## planned_lines.csv, one row per piece of a route (Lines 8 to 11)

The planned routes of the four lines that had not opened by the end of the tax data. They were traced from a network map of the metro company and placed on real coordinates with 20 running stations. The map shows an older eastern part of Line 10, which was drawn again after the present list of its 35 stations, along the Sadr and Babaei highways through Nobonyad. In the last step each route was moved so that it passes through the running stations that it will share with other lines. Before this step it missed them by 180 meters (median).

## night_lights.csv, one row per cell and year (2013 to 2025)

| Column | Meaning | Source |
|---|---|---|
| `light_noaa` | Night light, nW/cm²/sr | VIIRS yearly composite without outliers and background light, version 2.1 for 2013 to 2021 and 2.2 for later years (Earth Observation Group) |
| `clear_nights_noaa` | Cloud free observations behind it | Same |
| `light_nasa` | Night light, nW/cm²/sr | Black Marble VNP46A2, mean of the clear and snow free nights of the year |
| `good_nights_nasa` | Nights behind it | Same |

The value of a cell is the mean of the pixels that it covers, weighted by the area in common.

## Files used for the maps

`tehran_grid_with_metro_buffers_finall_1.gpkg` holds the shapes of the cells and `tehran_metro_stations_v2.json` the order of the stations along each line.
