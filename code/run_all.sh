#!/bin/bash
# Runs every program in order.  TAX_RECORDS and TAX_PANELS name the folders with the confidential data.
set -e
cd "$(dirname "$0")"
export PYTHONPATH="$PWD"
for program in 01_build_panels 02_descriptives 03_main_results 04_robustness 05_instrument 06_who_gains 07_companies \
               08_night_lights 09_business_level 10_chance_tests 11_further_checks 12_planned_lines tables figures; do
  echo "$program"
  python3 "$program.py" > /dev/null
done
