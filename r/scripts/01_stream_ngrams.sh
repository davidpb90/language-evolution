#!/usr/bin/env bash
# Stage 1: stream Google Books 1-gram files and keep only per-year count
# histograms (see ngram_histogram.pl). Raw files are never written to disk:
#
#   curl | gzip -dc | ngram_histogram.pl | gzip > <source>.tsv.gz
#
# Usage:
#   r/scripts/01_stream_ngrams.sh <corpus> <lang> [<lang> ...]
#     corpus: 2012 (20120701 release) or 2020 (20200217 release)
#     lang:   eng ger rus spa fre ita
#
# Environment:
#   LANGEVO_DATA  output folder (default: $HOME/data/language-evolution)
#   LANGEVO_JOBS  parallel streams (default: 3)
#
# Resumable: each finished source file gets a .done marker and is skipped on
# the next run. Progress goes to $LANGEVO_DATA/stream.log.
set -euo pipefail

DATA_DIR="${LANGEVO_DATA:-$HOME/data/language-evolution}"
JOBS="${LANGEVO_JOBS:-3}"
BASE_URL="http://storage.googleapis.com/books/ngrams/books"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FILTER="$SCRIPT_DIR/ngram_histogram.pl"
LOG="$DATA_DIR/stream.log"

log() { printf '%s %s\n' "$(date '+%Y-%m-%dT%H:%M:%S')" "$*" >> "$LOG"; }

# One source file: url -> histogram. Called by xargs below.
stream_one() {
  local corpus="$1" lang="$2" name="$3" url="$4"
  local dir="$DATA_DIR/hist/$corpus/$lang"
  local out="$dir/$name.tsv.gz"
  mkdir -p "$dir"
  if [[ -f "$out.done" ]]; then return 0; fi
  local attempt start
  for attempt in 1 2 3; do
    start=$(date +%s)
    log "START $corpus $lang $name attempt=$attempt"
    if curl -sfS --retry 5 --retry-delay 20 "$url" \
        | gzip -dc \
        | perl "$FILTER" 1800 \
        | gzip > "$out.tmp"; then
      mv "$out.tmp" "$out"
      touch "$out.done"
      log "DONE $corpus $lang $name seconds=$(( $(date +%s) - start ))"
      return 0
    fi
    log "FAILED $corpus $lang $name attempt=$attempt"
    rm -f "$out.tmp"
    sleep 30
  done
  return 1
}

if [[ "${1:-}" == "--one" ]]; then
  shift
  set -o pipefail
  stream_one "$@"
  exit $?
fi

corpus="${1:?corpus (2012 or 2020)}"
shift
[[ $# -gt 0 ]] || { echo "give at least one language" >&2; exit 2; }
mkdir -p "$DATA_DIR"

shards_2020() {
  case "$1" in
    eng) echo 24 ;; fre) echo 6 ;; ger) echo 8 ;;
    ita) echo 2 ;; rus) echo 2 ;; spa) echo 3 ;;
    *) echo "unknown language $1" >&2; return 1 ;;
  esac
}

jobs_file="$(mktemp)"
trap 'rm -f "$jobs_file"' EXIT
for lang in "$@"; do
  case "$corpus" in
    2012)
      for x in 0 1 2 3 4 5 6 7 8 9 a b c d e f g h i j k l m n o p q r s t \
               u v w x y z other pos punctuation; do
        echo "$corpus $lang $x $BASE_URL/googlebooks-$lang-all-1gram-20120701-$x.gz"
      done ;;
    2020)
      m=$(shards_2020 "$lang")
      for ((i = 0; i < m; i++)); do
        f=$(printf '1-%05d-of-%05d' "$i" "$m")
        echo "$corpus $lang $f $BASE_URL/20200217/$lang/$f.gz"
      done ;;
    *) echo "corpus must be 2012 or 2020" >&2; exit 2 ;;
  esac
done > "$jobs_file"

log "BEGIN corpus=$corpus langs=$* files=$(wc -l < "$jobs_file") jobs=$JOBS"
status=0
xargs -P "$JOBS" -L 1 "$0" --one < "$jobs_file" || status=$?
log "END corpus=$corpus langs=$* status=$status"
exit "$status"
