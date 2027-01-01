#!/usr/bin/env bash
#
# get_lipidome.sh : download the Martini 3 lipid parameters from the repository
# of the Martini Force Field Initiative. The files are theirs and are not part
# of memble. memble and memble-gui use this copy when M3_DIR is not set.
#
#   bash get_lipidome.sh            # download, or bring the copy up to date
#
# A lipid that is published elsewhere is added by copying its itp file into the
# directory printed at the end.
#
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=${M3_REPO:-https://github.com/Martini-Force-Field-Initiative/M3-Lipid-Parameters}
DEST=$HERE/M3-Lipid-Parameters
command -v git >/dev/null || { echo "git was not found; install git first"; exit 1; }
if [ -d "$DEST/.git" ]; then
  git -C "$DEST" pull --ff-only
else
  git clone --depth 1 "$REPO" "$DEST"
fi
DIR=$DEST/ITPs
for f in martini_v3.0.0.itp; do
  [ -f "$DIR/$f" ] || { echo "$f is not in $DIR; the layout of the repository has changed."
    echo "Find the directory that holds the itp files and give it as M3_DIR."; exit 1; }
done
# the inositol file also defines free head groups (INO...), which are not lipids
N=$(awk '/^\[ *moleculetype *\]/{g=1;next} g&&NF&&$1!~/^;/{if($1!~/^INO/)n++;g=0} END{print n+0}' \
    $(ls "$DIR"/*.itp | grep -v -e ions -e solvents -e hydrocarbons))
echo ""
echo ">>> $N lipid molecules are in $DIR"
echo ">>> memble uses this directory when M3_DIR is not set."
echo ">>> Names of the lipids of one file, for example:"
echo "      awk '/^\\[ *moleculetype/{g=1;next} g&&NF&&\$1!~/^;/{print \$1;g=0}' $DIR/martini_v3.0.0_phospholipids_PC_v2.itp"
