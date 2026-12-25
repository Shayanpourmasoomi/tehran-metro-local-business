#!/bin/bash
# Takes the tables and figures of the programs and builds the paper.
cd "$(dirname "$0")"
cp ../../tables/*.tex tables/
cp ../../figures/*.pdf figures/
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex > /dev/null || { tail -20 main.log; exit 1; }
cp main.pdf ../Pourmasoomi_Tajrishy_2026_Metro_Expansions_Tehran.pdf
