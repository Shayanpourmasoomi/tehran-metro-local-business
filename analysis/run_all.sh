set -e
for s in descriptives run_user pretrends_user district_adj hetero_10km robust_10km robust_def_b multitest_10km iv_validity_10km iv_ri_extra compare_sets nb06_analysis nb06_event iv_cohort_b honest_prep honest_approx cutoff_sensitivity event_studies; do
  t0=$(date +%s); PYTHONPATH=. python3 $s.py > log_$s.txt 2>&1; echo "$s $(( $(date +%s)-t0 ))s" >> timing.txt
done
echo ALLDONE >> timing.txt
