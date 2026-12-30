#!/usr/bin/env bash
# Linux. Stream the GPU output directly to ffmpeg. Never publish a partial MP4.
set -euo pipefail
sample="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
usage() {
    printf '%s [output.mp4] [tour|deep|fresh|packed|shade|spruce|snowfall]\n' "$0"
}
if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    usage
    exit 0
fi
if (( $# > 2 )); then
    usage >&2
    exit 2
fi
file="${1:-Snow.mp4}"
mode="${2:-tour}"
# Time is simulated at a fixed step. Changing the encoding speed never
# changes how the boot, the sphere or the displaced snow move.
fps=60
stride=1
case "$mode" in
    tour)
        # 66.50 seconds. Stop just before the cut back to the opening shot.
        frames=3989
        args=(--tour --ui)
        ;;
    deep|fresh|packed)
        frames=819
        args=(--orbit --feet)
        if [[ "$mode" == deep ]]; then
            args+=(--deep)
        elif [[ "$mode" == packed ]]; then
            args+=(--packed)
        fi
        ;;
    shade)
        frames=648
        args=(--shade --deep --feet)
        ;;
    spruce)
        frames=516
        args=(--shake --deep --light 5)
        ;;
    snowfall)
        # Two minutes of ordinary weather in 15 s, with no artificial refill.
        frames=3600
        fps=30
        stride=4
        args=(--trail)
        ;;
    *)
        printf 'Unknown recording mode "%s".\n' "$mode" >&2
        usage >&2
        exit 2
        ;;
esac
expected=$((frames / stride))
if [[ -e "$file" ]]; then
    printf 'The file "%s" already exists. Choose another name.\n' "$file" >&2
    exit 1
fi
command -v ffmpeg >/dev/null
command -v ffprobe >/dev/null
partial="$(mktemp --tmpdir="$(dirname -- "$file")" .snow-XXXXXXXX.mp4)"
trap 'rm -f -- "$partial"' EXIT
"$sample/run.sh" --hidden "${args[@]}" --width 1920 --height 1080 --frames "$frames" --fps "$fps" \
    --first "$stride" --stride "$stride" \
    --raw /dev/fd/3 3>&1 1>&2 | \
    ffmpeg -nostdin -hide_banner -loglevel warning -stats -y -f rawvideo -pix_fmt rgba \
    -video_size 1920x1080 -framerate 60 -i pipe:0 -an \
    -vf "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p" \
    -c:v libx264 -preset medium -crf 15 -colorspace bt709 -color_trc bt709 \
    -color_primaries bt709 -movflags +faststart "$partial"
written="$(ffprobe -v error -select_streams v:0 -show_entries stream=nb_frames -of csv=p=0 "$partial")"
if [[ "$written" != "$expected" ]]; then
    printf 'Recording incomplete. Received %s of %s frames.\n' "$written" "$expected" >&2
    exit 1
fi
mv -nT -- "$partial" "$file"
[[ ! -e "$partial" ]]
