# collect the stage 24 runs (three machines) until all have finished
mkdir -p stage24 stage24_su3
until [ $(ls stage24/*.done 2>/dev/null | wc -l) -ge 102 ] && [ $(ls stage24_su3/*.done 2>/dev/null | wc -l) -ge 8 ]; do sleep 120
 timeout 60 rsync -a --exclude=queue.log --min-size=1 -e "ssh -p 60022 -o ConnectTimeout=15" lenore_remote:higgs_matching/stage24/ stage24/ 2>/dev/null
 timeout 60 rsync -a --include='*.done' --exclude='*' -e "ssh -p 60022 -o ConnectTimeout=15" lenore_remote:higgs_matching/stage24/ stage24/ 2>/dev/null
 timeout 60 rsync -a --exclude=queue.log -e "ssh -o ConnectTimeout=15" loranne:higgs_matching/stage24_su3/ stage24_su3/ 2>/dev/null
 grep -h FAIL stage24/queue.log 2>/dev/null && break
done
ls stage24/*.done | wc -l; ls stage24_su3/*.done | wc -l
