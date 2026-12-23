#!/bin/zsh
set -eu
site=${1:?Provide the Orca website assets directory}
out="${0:A:h}/../../../docs/assets"
src="$site/v1-field.mp4"
[[ $(shasum -a 256 "$src" | cut -d' ' -f1) = 6408f1f819e313944bda9b43c3e5e5970d62539182d2e302e04612ddf8683336 ]]
[[ $(shasum -a 256 "$site/v1-field.webp" | cut -d' ' -f1) = 7a2abe252ebde7c14645b11710d2d3e5de9b787d2136a8c7919934714d2a52b4 ]]
base=$(mktemp -d "${TMPDIR:-/tmp}/rf-v1-XXXXXXXX")
trap 'rm -f "$base"/frame*.png(N) "$base"/loop.webp(N); rmdir "$base"' EXIT
ffmpeg -nostdin -loglevel error -i "$src" -an -vf 'scale=1024:-2:flags=lanczos' -fps_mode vfr -compression_level 1 "$base/frame%04d.png"
frames=("$base"/frame*.png)
(( ${#frames} == 288 ))
args=()
for i in {1..288}; do
    args+=(-d $((42 - (i % 3 == 2))) "${frames[i]}")
done
img2webp -loop 0 -lossy -q 78 -m 4 "${args[@]}" -o "$base/loop.webp"
cp "$site/v1-field.webp" "$out/rf-field-still.webp"
cp "$base/loop.webp" "$out/rf-field.webp"
