cd "$(dirname "$0")"
for v in noiv iv; do
  if [ $v = iv ]; then PRE='\def\withiv{1}\input{main}'; else PRE='\input{main}'; fi
  pdflatex -interaction=nonstopmode -jobname=paper_$v "$PRE" >/dev/null 2>&1
  bibtex paper_$v >/dev/null 2>&1
  pdflatex -interaction=nonstopmode -jobname=paper_$v "$PRE" >/dev/null 2>&1
  pdflatex -interaction=nonstopmode -jobname=paper_$v "$PRE" > log_$v.txt 2>&1
  echo "== $v"; grep -E "^!|undefined|Overfull \\\\hbox \(([2-9][0-9]|[1-9][0-9][0-9])" paper_$v.log | sort | uniq -c | head
  pdfinfo paper_$v.pdf | grep Pages
done
