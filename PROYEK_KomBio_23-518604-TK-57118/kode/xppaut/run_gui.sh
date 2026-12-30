#!/usr/bin/env bash
# Drives the XPPAUT window (xppaut 6.11 binary, Debian package xppaut) in a virtual display:
# AUTO continuation of equilibria and cycles, and phase planes. Needs xppaut, Xvfb, xdotool, ImageMagick.
# Output: auto_class{1,2}.dat (AUTO "Write pts": J, Vmax, Vmin, type, branch) and PNG screenshots.
# Types: 1 stable equilibrium, 2 unstable equilibrium, 3 stable cycle, 4 unstable cycle.
set -u
cd "$(dirname "$0")"; OUT="${1:-.}"; mkdir -p "$OUT"
export DISPLAY=:77; Xvfb :77 -screen 0 1500x1000x24 >/dev/null 2>&1 & XV=$!; sleep 1
PID=""; stop(){ [ -n "$PID" ] && kill "$PID" 2>/dev/null; PID=""; }; trap 'stop; kill $XV 2>/dev/null' EXIT
k(){ for c in "$@"; do xdotool key "$c"; sleep .4; done; }
clr(){ for _ in $(seq "$1"); do xdotool key BackSpace; done; }
start(){ stop; sleep 1; xppaut "$1" >"$OUT/${1%.ode}.log" 2>&1 & PID=$!; sleep 3
  W=$(xdotool search --name 'XPP Ver' | tail -1); xdotool windowsize "$W" 900 640; sleep 1; xdotool windowfocus "$W"; }
auto(){ # ode, number of Tab presses to reach the Hopf label, output tag
  start "$1"; k f a; sleep 2; A=$(xdotool search --name AUTO | tail -1); xdotool windowsize "$A" 1000 760; sleep 1
  xdotool windowmove "$A" 0 0; xdotool mousemove 500 300; xdotool windowfocus "$A"
  k r s; sleep 6; k a i; sleep 1; xdotool mousemove 85 304 click 1; sleep 1; xdotool mousemove 500 300
  k g; for _ in $(seq "$2"); do k Tab; done; k Return; sleep .5; k r p; sleep 35
  k f w; sleep 1; clr 30; xdotool type --delay 60 "points.tmp"; k Return; sleep 2
  import -window root -crop 896x680+105+17 "$OUT/auto_$3.png"; grep -vi nan points.tmp* > "$OUT/auto_$3.dat"; rm -f points.tmp*; }
phase(){ # ode, J, total, ymax, tag, points
  local y=$4 tag=$5; sed "s/par j=0/par j=$2/;s/total=800/total=$3/" "$1" > pp.ode; shift 5; start pp.ode
  k n n; sleep 1; k d d; sleep .6; clr 4; xdotool type 18; k Return; sleep 1
  for q in "$@"; do X=$(python3 -c "print(round(180+(${q%,*}+75)*697/125))"); Y=$(python3 -c "print(round(519-(${q#*,}+0.05)*444/($y+0.05)))")
    k i m; xdotool mousemove "$X" "$Y" click 1; sleep 1.2; done
  xdotool mousemove 400 590; k Escape; sleep .5; import -window root -crop 794x526+107+41 "$OUT/phase_$tag.png"; rm -f pp.ode "$OUT/pp.log"; }
auto class2.ode 1 class2
auto class1.ode 3 class1
phase class2.ode 90 500 0.75 class2_J90 -60,0.015 -33,0.13 -22,0.2 20,0.3
phase class1.ode 30 300 0.65 class1_J30 -20,0.02 -40,0.3 10,0.2 -26,0.005
