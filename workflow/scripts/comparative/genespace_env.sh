# genespace_env.sh -- source this (". workflow/scripts/comparative/genespace_env.sh"); do not run it.
# Loads the genespace module, which brings GENESPACE v1.3.1 and the tools it calls (R, its own OrthoFinder v2.5.5,
# MCScanX, DIAMOND). Used by scan_genespace_run (gene_scan.smk), and by hand to test a node.
# A Slurm job's shell may not define the module command, so it is set up first from the module system's init
# script, as modinit in scripts/curation/jbat_round.sh does. nounset is off meanwhile, because init scripts and the
# module function can read variables that are unset. scan_genespace_run failed twice on 2026-12-15 with
# "cannot load the genespace module", the reason hidden (2>/dev/null); everything is reported here instead,
# the module's own messages included.
# Returns 0 when the module is loaded and Rscript and orthofinder are on PATH, else 1.
_gs_u=""
case $- in *u*) _gs_u=yes; set +u ;; esac
_gs_rc=1
echo "genespace_env: host $(hostname), shell options $-"
if type module > /dev/null 2>&1; then
  echo "genespace_env: module command already defined"
else
  for _gs_f in /etc/profile.d/modules.sh /usr/share/Modules/init/bash "${MODULESHOME:-/none}/init/bash" \
               /etc/profile.d/lmod.sh /etc/profile.d/z00_lmod.sh /usr/share/lmod/lmod/init/bash; do
    if [ -r "$_gs_f" ] && . "$_gs_f" > /dev/null 2>&1 && type module > /dev/null 2>&1; then
      echo "genespace_env: module command set up from $_gs_f"
      break
    fi
  done
fi
if type module > /dev/null 2>&1; then
  if module load genespace; then
    if command -v Rscript > /dev/null && command -v orthofinder > /dev/null; then
      _gs_rc=0
      echo "genespace_env: genespace loaded; Rscript $(command -v Rscript); orthofinder $(command -v orthofinder); MCScanX $(command -v MCScanX || echo 'not on PATH')"
    else
      echo "genespace_env: genespace loaded, but Rscript or orthofinder is not on PATH"
    fi
  else
    echo "genespace_env: module load genespace FAILED (its messages are above)"
  fi
else
  echo "genespace_env: no module command (MODULESHOME=${MODULESHOME:-unset}; tried the init scripts listed in this file)"
fi
[ -n "$_gs_u" ] && set -u
return "$_gs_rc"
