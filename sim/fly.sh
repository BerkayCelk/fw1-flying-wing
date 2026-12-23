#!/bin/sh
# FW-1 FlightGear launcher (FlightGear 2024.1 flatpak).
#
#   ./sim/fly.sh                      start in the air over EGKL (grass, UK), noon
#   ./sim/fly.sh --ground             start parked on the EGKL runway
#   ./sim/fly.sh --airport=LTBA --runway=35L
#   ./sim/fly.sh --airport=EGKL --altitude=200 --vc=30 --time=afternoon
#   ./sim/fly.sh --duration=40 --log=/tmp/fw1.log   auto-quit (tests)
#
# Units: --altitude is feet MSL (FlightGear: 500 -> 500 ft MSL, verified in
# the log).  EGKL field elevation is 66 ft, so the default 116 ft MSL is
# 50 ft above the runway.  --vc is knots.
# 50 ft ~ 15 m, 25 kt ~ 12.9 m/s (just above the FW-1 stall speed).
# The requested FG options are intentionally explicit here so the package can
# be checked without the launcher GUI.

set -eu

SIM_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
AIRPORT=EGKL          # Deanland, 25 m grass runway - good for belly landings
RUNWAY=06
ALT_FT=116            # ft MSL; EGKL field elevation 66 ft + 50 ft AGL
VC_KT=25
TOD=noon
MODE=air              # air | ground
DURATION=
LOG=
GEOM=
HUD=0
EXTRA=

usage() {
    cat <<'EOF'
Usage: fly.sh [options]
  --ground             start on the runway instead of in the air
  --airport=ICAO       starting airport (default EGKL, grass)
  --runway=NN          starting runway (default 06)
  --altitude=FT        in-air altitude, feet MSL (default 116 = 50 ft AGL at EGKL)
  --vc=KT              in-air initial airspeed, knots (default 25)
  --time=TOD           real|dawn|morning|noon|afternoon|dusk|evening|midnight
  --noon               alias for --time=noon (the default)
  --geometry=WxH       window size, e.g. 1280x720
  --hud                show the 2D HUD
  --duration=SEC       quit after SEC seconds (for automated tests)
  --log=FILE           write the FlightGear log to FILE
  -h, --help           this text
EOF
}

while [ $# -gt 0 ]; do
    case "$1" in
        --ground) MODE=ground ;;
        --air) MODE=air ;;
        --airport=*) AIRPORT="${1#*=}" ;;
        --runway=*) RUNWAY="${1#*=}" ;;
        --altitude=*) ALT_FT="${1#*=}" ;;
        --vc=*) VC_KT="${1#*=}" ;;
        --time=*) TOD="${1#*=}" ;;
        --noon) TOD=noon ;;
        --geometry=*) GEOM="${1#*=}" ;;
        --duration=*) DURATION="${1#*=}" ;;
        --log=*) LOG="${1#*=}" ;;
        --hud) HUD=1 ;;
        --prop:*) EXTRA="$EXTRA $1" ;;
        -h|--help) usage; exit 0 ;;
        *) echo "fly.sh: unknown option '$1'" >&2; usage >&2; exit 2 ;;
    esac
    shift
done

ARGS="--launcher=0 --aircraft=FW1 --fg-aircraft=$SIM_DIR"
[ -n "$GEOM" ] && ARGS="$ARGS --geometry=$GEOM"
[ "$HUD" = 1 ] && ARGS="$ARGS --hud"

ARGS="$ARGS --timeofday=$TOD --airport=$AIRPORT --runway=$RUNWAY"
if [ "$MODE" = ground ]; then
    ARGS="$ARGS --on-ground"
else
    ARGS="$ARGS --in-air --altitude=$ALT_FT --vc=$VC_KT"
    # start trimmed for 13 m/s (AVL/JSBSim trim: elevon ~3 deg TE-down, ~55 % throttle)
    ARGS="$ARGS --prop:/controls/flight/elevator=0.12 --prop:/fdm/jsbsim/fcs/throttle-cmd-norm=0.55 --prop:/controls/flight/aileron-trim=0.006"
fi

ARGS="$ARGS$EXTRA"
CMD="flatpak run --filesystem=$SIM_DIR:ro --command=fgfs org.flightgear.FlightGear $ARGS"

if [ -n "$LOG" ]; then
    echo "fly.sh: $CMD" >"$LOG"
    if [ -n "$DURATION" ]; then
        timeout -s INT "$DURATION" $CMD >>"$LOG" 2>&1 || true
    else
        $CMD >>"$LOG" 2>&1
    fi
elif [ -n "$DURATION" ]; then
    timeout -s INT "$DURATION" $CMD || true
else
    exec $CMD
fi
