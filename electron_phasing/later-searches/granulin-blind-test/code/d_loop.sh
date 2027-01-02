cd /home/user/gr/code; one(){ r=$1; for i in $(seq 200); do grep -q "^$r images" ../conv.log && break; sleep 5; done; rm -f ../pr/$r/strong.refl; GF=3 timeout 200 bash d_go.sh $r; GF=3 timeout 300 bash d_all.sh $r; }; export -f one
printf '%s\n' "$@" | xargs -P 3 -I{} bash -c 'one {} > ../pr/log_{}.txt 2>&1'
