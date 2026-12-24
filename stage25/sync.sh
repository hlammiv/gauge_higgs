timeout 100 rsync -a --exclude=queue.log -e "ssh -p 60022 -o ConnectTimeout=15" lenore_remote:higgs_matching/stage25/ stage25/
