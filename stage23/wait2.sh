until [ -e stage23/wedge_p23_w4.finished ] && [ -e stage23/wedge_p23_w6.finished ]; do sleep 60; timeout 60 rsync -a --exclude=queue.log -e "ssh -p 60022 -o ConnectTimeout=15" lenore_remote:higgs_matching/stage23/ stage23/ 2>/dev/null; done
python3 scripts/heff_wedge.py ana 4 600; python3 scripts/heff_wedge.py ana 6 900
