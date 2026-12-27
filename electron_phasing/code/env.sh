export PATH=/home/user/tools/mm/envs/dials/bin:$PATH; export CONDA_PREFIX=/home/user/tools/mm/envs/dials; for f in $CONDA_PREFIX/etc/conda/activate.d/*.sh; do [ -r $f ] && . $f; done 2>/dev/null
