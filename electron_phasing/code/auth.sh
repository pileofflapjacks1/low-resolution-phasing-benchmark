#!/bin/bash
# auth.sh half starts jobs : the authors' program on my integrated data
cd /home/user/ed/authors/SSpence-main; F=$(for r in $(cat /home/user/ed/$1.txt); do echo /home/user/ed/re/$r/integrated.expt; done)
/home/user/ed/venv/bin/python -m sspence $F --space-group P1211 --formula C202H315N55O64S6 --z 2 --resolution 2.0 --two-beam --starts $2 --jobs $3 --out /home/user/ed/auth_$1${4}
