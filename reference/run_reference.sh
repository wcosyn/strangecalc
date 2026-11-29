#!/bin/bash
# SPDX-License-Identifier: GPL-2.0-or-later
# Phase 0: generate reference outputs from the ORIGINAL strangeCalculator binary
# (Debian 7 / ROOT 5.34 build) on the server disk image, without root or Docker.
#
#   usage: reference/run_reference.sh [IMAGE_MOUNT] [JOBS]
#          IMAGE_MOUNT  where rprmodel.squashfs is mounted (default /run/media/$USER/disk)
#          JOBS         parallel runs (default 4)
#
# The binary is run inside a bubblewrap sandbox: the image is bind-mounted read-only as /,
# so all hard-coded paths (/usr/local/StrangCalc, ...) resolve exactly as on the old server.
# The network is unshared. Needs `bwrap` (apt install bubblewrap) and `gcc` for the shim.
#
# Two quirks of the original binary are worked around:
#  * It aborts with "double free or corruption" inside the static destructors at exit
#    (rc=134), AFTER all results are written. Because stdout is block-buffered when
#    redirected, the table would be lost, so tools/unbuf.c is LD_PRELOADed to make
#    stdout unbuffered. The rc is recorded but is not treated as a failure.
#  * Observables are computed live; nothing is read from precomputed grids.
#
# Output: reference/data/<id>.txt (stdout), reference/data/<id>.err (stderr, minus ROOT noise),
#         reference/manifest.tsv (id <TAB> rc <TAB> lines <TAB> arguments)
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
IMG=${1:-/run/media/$USER/disk}
JOBS=${2:-4}
OUT=$HERE/data
BIN=/usr/local/StrangCalc/bin/strangeCalculator
[ -x "$IMG$BIN" ] || { echo "strangeCalculator not found under $IMG" >&2; exit 1; }
command -v bwrap >/dev/null || { echo "bwrap missing" >&2; exit 1; }

WORK=$(mktemp -d); trap 'rm -rf "$WORK"' EXIT
gcc -shared -fPIC -O1 -o "$WORK/unbuf.so" "$HERE/tools/unbuf.c" || exit 1
mkdir -p "$OUT"; rm -f "$OUT"/*

# ---- the run matrix -------------------------------------------------------------------
# job file: one line per run:  <id> <arguments...>
JOBFILE=$WORK/jobs.txt; : > "$JOBFILE"
add() { echo "$*" >> "$JOBFILE"; }

POL="S,T,P,E,F,G,H,C_x,C_z,O_x,O_z,C_xp,C_zp,O_xp,O_zp,T_x,T_z,L_x,L_z,T_xp,T_zp,L_xp,L_zp"
AMP="a1_R,a1_I,a2_R,a2_I,a3_R,a3_I,a4_R,a4_I,h1_R,h1_I,h2_R,h2_I,h3_R,h3_I,h4_R,h4_I"
ELEC_NOEPS="diff_l,diff_t,diff_tl_unpol,diff_tt_unpol,diff_tl_epol,diff_tt_epol"
ELEC_EPS="diff_t+l,induced_pol_y,induced_pol_n,transf_pol_x,transf_pol_z,transf_pol_l,transf_pol_t"
COS="costhkcm,-0.9,0.9,steps:7"

# model:iso:bg  (bg=1 adds the pure-background variant, only offered for RPR models)
for combo in rpr-2011:1:1 rpr-2007:1:1 rpr-2007:2:1 rpr-2007:3:1 VR-2014:1:0 VR-2014:8:0 VR-2014:10:0; do
  IFS=: read model iso bg <<< "$combo"
  case $iso in
    1)    EL="1.1,1.5,2.0,2.5"; WRANGE="wlab,0.95,2.6,steps:12"; WL="1.7,1.9,2.2" ;;   # K+ Lambda
    2|3)  EL="1.3,1.7,2.2";     WRANGE="wlab,1.1,2.6,steps:10"; WL="1.8,2.0,2.2" ;;   # Sigma
    8|10) EL="0.3,0.5,0.8,1.2"; WRANGE="wlab,0.2,1.5,steps:14"; WL="1.3,1.5,1.8" ;;   # pions
  esac
  for var in "" "-background"; do
    [ -n "$var" ] && [ "$bg" = 0 ] && continue
    m=$model; extra=""
    [ -n "$var" ] && extra="pure-background=true"
    P="type=photo iso=$iso model=$m $extra elec-norm=0"
    b="${model}_iso${iso}${var}"
    add "${b}_photo_totcs  $P obs=totcs ang-diff=Omega energy-var=$WRANGE"
    add "${b}_photo_diffcs $P obs=diffcs ang-diff=Omega energy-var=wlab,$EL,list angular-var=$COS"
    add "${b}_photo_pol    $P obs=$POL ang-diff=Omega energy-var=wlab,$EL,list angular-var=$COS"
    add "${b}_photo_amp    $P obs=$AMP ang-diff=Omega energy-var=wlab,$EL,list angular-var=$COS"
    add "${b}_photo_dsdt   $P obs=diffcs ang-diff=t energy-var=wlab,$EL,list angular-var=t,0,1,steps:6"
    E="type=electro iso=$iso model=$m $extra"
    for norm in 0 1; do
      add "${b}_electro_noeps_norm$norm $E elec-norm=$norm obs=$ELEC_NOEPS ang-diff=Omega energy-var=w,$WL,list angular-var=$COS Q2-var=qsquared,0.5,1.0,list"
    done
    add "${b}_electro_eps   $E elec-norm=0 obs=$ELEC_EPS ang-diff=Omega energy-var=w,$WL,list angular-var=$COS Q2-var=qsquared,0.5,1.0,list electron-var=epsilon,0.3,0.7,list"
    add "${b}_electro_dsdt  $E elec-norm=0 obs=diff_t+l,diff_tl_unpol ang-diff=t energy-var=w,$WL,list angular-var=t,0,1,steps:4 Q2-var=qsquared,0.5,list electron-var=epsilon,0.5,list"
  done
done

# variants of the kinematic-variable options (one photo + one electro channel each)
V="type=photo iso=1 model=rpr-2011 elec-norm=0 obs=diffcs,S ang-diff=Omega"
add "variants_photo_s      $V energy-var=s,3.0,4.0,list angular-var=costhkcm,-0.5,0.5,list"
add "variants_photo_wcm    $V energy-var=wcm,0.9,1.1,list angular-var=costhkcm,-0.5,0.5,list"
add "variants_photo_w      $V energy-var=w,1.8,2.1,list angular-var=costhkcm,-0.5,0.5,list"
add "variants_photo_u      $V energy-var=wlab,1.5,2.0,list angular-var=u,0,1,steps:4"
add "variants_photo_stepsz $V energy-var=wlab,1.2,2.0,intervals:0.2 angular-var=costhkcm,-0.8,0.8,intervals:0.4"
add "variants_photo_sync   $V energy-var=wlab,1.5,2.0,2.5,list angular-var=costhkcm,-0.5,0.0,0.5,list sync-lists=true"
add "variants_electro_Ee   type=electro iso=1 model=rpr-2011 elec-norm=0 obs=diff_t+l,transf_pol_l ang-diff=Omega energy-var=w,1.8,2.0,list angular-var=costhkcm,-0.5,0.5,list Q2-var=qsquared,1.0,list electron-var=electronEnergy,4.0,6.0,list"
add "variants_electro_fixed type=electro iso=8 model=VR-2014 elec-norm=0 obs=diff_t+l ang-diff=Omega energy-var=w,1.5 angular-var=costhkcm,0.0 Q2-var=qsquared,0.5 electron-var=epsilon,0.5"

# ---- execution ------------------------------------------------------------------------
runone() {
  line=$1; id=${line%% *}; args=${line#* }
  # shellcheck disable=SC2086
  timeout 1800 bwrap --ro-bind "$IMG" / --proc /proc --dev /dev --tmpfs /tmp \
      --ro-bind "$WORK/unbuf.so" /tmp/unbuf.so --chdir /tmp --setenv LD_PRELOAD /tmp/unbuf.so \
      --unshare-net --die-with-parent "$BIN" $args \
      > "$OUT/$id.txt" 2> "$OUT/$id.err.raw"
  rc=$?
  grep -v 'TClassTable::Add\|^\*\*\* glibc\|^=====\|^/lib\|^/usr/\|^[0-9a-f]\{6,\}-[0-9a-f]\{6,\} ' "$OUT/$id.err.raw" > "$OUT/$id.err"
  rm -f "$OUT/$id.err.raw"; [ -s "$OUT/$id.err" ] || rm -f "$OUT/$id.err"
  printf '%s\t%s\t%s\t%s\n' "$id" "$rc" "$(wc -l < "$OUT/$id.txt")" "$args" > "$OUT/$id.meta"
}
export -f runone; export IMG WORK OUT BIN

echo "$(wc -l < "$JOBFILE") runs, $JOBS parallel"
tr '\n' '\0' < "$JOBFILE" | xargs -0 -P "$JOBS" -I{} bash -c 'runone "$1"' _ {}
sort "$OUT"/*.meta > "$HERE/manifest.tsv"; rm -f "$OUT"/*.meta
( cd "$OUT" && sha256sum *.txt > "$HERE/SHA256SUMS" )
echo "done: $(wc -l < "$HERE/manifest.tsv") runs; empty outputs:"
awk -F'\t' '$3<3 {print "  " $1 " (rc=" $2 ")"}' "$HERE/manifest.tsv"
