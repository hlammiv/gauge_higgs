# desktop, after the 4^4 coolings: 2T end point (8 at a time) and the 6^4 coolings of lenore from the end of the list (6 at a time); finished ones are pushed to lenore so that it skips them
while pgrep -f "[x]args -a p26_cool4.jobs" >/dev/null; do sleep 20; done
sync6() { timeout 60 rsync -a --include='*_L6_*_s60?.*' --exclude='*' lenore_remote:higgs_matching/stage25/gs/ stage25/gs/; timeout 60 rsync -a --include='*_L6_*_s60?.*' --exclude='*' stage25/gs/ lenore_remote:higgs_matching/stage25/gs/; }
sync6
bash stage25/xrun.sh p26_end2T.jobs stage26 8 & a=$!
bash stage25/xrun.sh p26_cool6r.jobs stage25/gs 6 & b=$!
while kill -0 $a 2>/dev/null || kill -0 $b 2>/dev/null; do sleep 240; sync6; done
