#!/bin/bash
# Promote staged catalogue-reference results (results_catref/<base>) into the published dirs.
#   DRY=1 bash catref_promote.sh <tag> <list>     (rows: name, barcode, pub, work)
# Files: coat_color.json traits_result.json omia_result.json. A kit is promoted when any of them differs; then all three
# are backed up as <file>.pre-<tag>.json and the staged copies written (fresh mtime, so republish_files.sh picks it up).
D=/u/project/pellegrini/gkislik/dogs; cd $D
TAG=${1:?tag}; LIST=${2:?list}; DRY=${DRY:-1}
FILES=${FILES:-"coat_color.json traits_result.json omia_result.json"}
n=0; prom=0; same=0; nost=0; newer=0
declare -A fc
while IFS=$'\t' read -r name barcode pub work; do
  [[ -n "$name" && -n "$pub" ]] || continue
  n=$((n+1)); base=$(basename "$pub"); st=$D/${STAGE_ROOT:-results_catref}/$base
  [[ -s "$st/.done" ]] || { nost=$((nost+1)); continue; }
  diff=0
  for f in $FILES; do
    [[ -f "$st/$f" ]] || continue
    if ! cmp -s "$st/$f" "$pub/$f"; then diff=1; fc[$f]=$(( ${fc[$f]:-0} + 1 )); fi
    [[ "$pub/$f" -nt "$st/.done" ]] && { newer=$((newer+1)); echo "NEWER $base $f"; }
  done
  # other files the staging touched?
  for g in "$st"/*.json; do b=$(basename "$g"); case " $FILES " in *" $b "*) continue;; esac
    [[ -f "$pub/$b" ]] && ! cmp -s "$g" "$pub/$b" && fc[other:$b]=$(( ${fc[other:$b]:-0} + 1 )); done
  if [[ $diff -eq 0 ]]; then same=$((same+1)); continue; fi
  prom=$((prom+1))
  if [[ $DRY == 0 ]]; then
    for f in $FILES; do
      [[ -f "$st/$f" ]] || continue
      [[ -f "$pub/${f%.json}.pre-$TAG.json" ]] || cp -p "$pub/$f" "$pub/${f%.json}.pre-$TAG.json"
      cp "$st/$f" "$pub/$f.tmp.$$" && mv "$pub/$f.tmp.$$" "$pub/$f"
    done
  fi
done < "$LIST"
echo "rows=$n promoted=$prom unchanged=$same no_staging=$nost newer_than_staging=$newer DRY=$DRY"
for k in "${!fc[@]}"; do echo "  differs $k: ${fc[$k]}"; done
