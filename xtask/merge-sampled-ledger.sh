#!/bin/sh
# Written for solidcorex. Apache-2.0.
# A git merge driver for docs/05-status.md (.gitattributes `merge=sampled-ledger`): the text
# outside the generated sampled-ledger block merges as git's own three-way merge would; the
# block between the markers keeps ours, since every branch that moves a site or adds an Owed
# kind rewrites it. Rerun `cargo xtask sampled-ledger` after the merge to bring it up to date.
# A clone without the driver configured merges the file as plain text. To configure it:
#   git config merge.sampled-ledger.name "docs/05: merge around the generated ledger"
#   git config merge.sampled-ledger.driver "sh xtask/merge-sampled-ledger.sh %O %A %B"
set -eu
B='<!-- sampled-ledger:begin -->'
E='<!-- sampled-ledger:end -->'
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
# The file with the block emptied (the markers kept), and the block alone.
strip() { awk -v b="$B" -v e="$E" '$0 == e { skip = 0 } !skip { print } $0 == b { skip = 1 }' "$1" > "$2"; }
strip "$1" "$t/base"
strip "$2" "$t/ours"
strip "$3" "$t/theirs"
awk -v b="$B" -v e="$E" '$0 == e { on = 0 } on { print } $0 == b { on = 1 }' "$2" > "$t/block"
rc=0
git merge-file -L ours -L base -L theirs "$t/ours" "$t/base" "$t/theirs" || rc=$?
awk -v b="$B" -v f="$t/block" '{ print } $0 == b { while ((getline l < f) > 0) print l }' "$t/ours" > "$2"
exit "$rc"
