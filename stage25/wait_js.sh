until [ $(ls stage25/jump/*.done 2>/dev/null | wc -l) -ge $(wc -l < p25_jump.jobs) ]; do sleep 20; done; echo done
