#!/usr/bin/env bash
# Download the Operation Outbreak data of Wenzhou-Kean University (2023) from Zenodo
# into operation-outbreak/data/ and check the MD5 sums published by Zenodo.
#
# Data: doi:10.5281/zenodo.10674401, licence CC BY 4.0.
set -euo pipefail

dir="$(cd "$(dirname "$0")" && pwd)/data"
mkdir -p "$dir"
record=10674401

for f in histories.csv participants.csv format.txt; do
	if [ ! -s "$dir/$f" ]; then
		echo "downloading $f"
		curl -fL --retry 3 -o "$dir/$f" "https://zenodo.org/records/$record/files/$f?download=1"
	fi
	want=$(curl -fsS "https://zenodo.org/api/records/$record" |
		python3 -c "import json,sys; print(next(x['checksum'] for x in json.load(sys.stdin)['files'] if x['key']=='$f').split(':')[1])")
	have=$(md5sum "$dir/$f" | cut -d' ' -f1)
	[ "$want" = "$have" ] || { echo "MD5 mismatch for $f" >&2; exit 1; }
	echo "$f OK"
done
