for d in T20 T10; do for a in "$@"; do python cmp.py $d $a; set -- "$@"; s=($a); [ -n "${s[1]}" ] && python build.py $d $a; done; done
