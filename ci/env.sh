# Shared setup for every ArgonMD benchmark combination.
if ! command -v module >/dev/null 2>&1; then
  . /opt/software/pc2/lmod/lmod/init/bash
fi
module reset
cpu_arch=znver5
optlevel=3
