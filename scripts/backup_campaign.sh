#!/usr/bin/env bash
# backup_campaign.sh: second copy, on lenore (~/higgs_matching/backup), of everything of the matching campaign that is not in git (raw outputs, lattices, markers), plus commits not yet on GitHub.
# Never contains literature/. Verified by checksum. Runs still in progress are included as they are; run again when they are done.
set -e; W=$(mktemp -d); D=$(date +%Y%m%d); trap 'rm -rf "$W"' EXIT
git ls-files -z -o stage* phase[0-9d]* pure* opt_* remote_only | nice -n 19 tar --null -T - -c --zstd -f $W/campaign_data_$D.tar.zst
git log --name-only --pretty= origin/$(git branch --show-current)..HEAD | grep -E '^literature/' && { echo "literature in unpushed commits, no bundle"; exit 1; }
git bundle create $W/commits_since_push_$D.bundle origin/$(git branch --show-current)..HEAD 2>/dev/null
(cd $W; sha256sum *.zst *.bundle > SUMS_$D; ls -la)
ssh lenore_remote mkdir -p higgs_matching/backup; rsync -q $W/* lenore_remote:higgs_matching/backup/; ssh lenore_remote "cd higgs_matching/backup; sha256sum -c SUMS_$D; tar --zstd -tf campaign_data_$D.tar.zst | wc -l"
