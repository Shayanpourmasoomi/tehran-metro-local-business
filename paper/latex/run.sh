cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode -jobname=paper main >/dev/null 2>&1
bibtex paper >/dev/null 2>&1
pdflatex -interaction=nonstopmode -jobname=paper main >/dev/null 2>&1
pdflatex -interaction=nonstopmode -jobname=paper main > log.txt 2>&1
grep -E "^!|undefined|Overfull \\\\hbox \(([2-9][0-9]|[1-9][0-9][0-9])" paper.log | sort | uniq -c | head
pdfinfo paper.pdf | grep Pages
