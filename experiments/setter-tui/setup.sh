#!/bin/sh
# Builds the word lists in data/ (gitignored). A few seconds, once only.
set -e
cd "$(dirname "$0")"; mkdir -p data
# `both` is the American scored list plus British spellings. Accents are dropped:
# a grid holds only A to Z, and the app drops them from the words you type too.
sed 'y/àáâäåçèéêëíîïñóôöûü/aaaaaceeeeiiinooouu/' /usr/share/dict/british-english |
  LC_ALL=C grep -E '^[a-z]{3,}$' | tr a-z A-Z | LC_ALL=C sort -u > data/brit.txt
{ grep . ../../dicts/cwl50.dict; sed 's/$/;75/' data/brit.txt; } |
  LC_ALL=C sort -t';' -k1,1 -k2,2nr | awk -F';' '!s[$1]++' > data/both.txt
