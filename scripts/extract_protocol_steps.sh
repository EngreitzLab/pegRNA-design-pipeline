#!/usr/bin/env bash
#
# Split log.sh into one file per protocol step, for figure screenshots.
#
#   ./scripts/extract_protocol_steps.sh
#
# Writes docs/protocol_steps/stepN.sh containing only the lines between the
# `# >>> SCREENSHOT N >>>` and `# <<< SCREENSHOT N <<<` markers, with the
# markers themselves removed. Open one of those files, screenshot it, and the
# framing is already right: no scrolling, no surrounding commentary.
#
# Keeping log.sh as the single source means the figures cannot drift away
# from the commands the protocol actually documents -- re-run this after
# editing log.sh.

set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SRC="$REPO/log.sh"
DEST="$REPO/docs/protocol_steps"

[[ -s "$SRC" ]] || { echo "not found: $SRC" >&2; exit 1; }

mkdir -p "$DEST"
rm -f "$DEST"/step*.sh

awk -v dest="$DEST" '
    /^# >>> SCREENSHOT [0-9]+ >>>$/ {
        n = $4
        out = dest "/step" n ".sh"
        printf "" > out          # truncate
        inblock = 1
        next
    }
    /^# <<< SCREENSHOT [0-9]+ <<<$/ { inblock = 0; next }
    inblock { print >> out }
' "$SRC"

for f in "$DEST"/step*.sh; do
    # Trim leading and trailing blank lines so the screenshot has no
    # dead space at the top or bottom.
    printf '%s\n' "$(< "$f")" > "$f.tmp" && mv "$f.tmp" "$f"
    printf '  %-34s %2s lines, longest %2s chars\n' \
        "${f#"$REPO"/}" "$(wc -l < "$f")" "$(awk '{ if (length > m) m = length } END { print m }' "$f")"
done

echo
echo "Longest line should stay under ~78 characters so the screenshots are"
echo "legible at one column width."
