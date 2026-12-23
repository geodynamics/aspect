#!/bin/bash

# Purpose: Test the header style and copyright year of source files. The style
#          should match the REUSE specification in this folder, and the latest copyright
#          year should match the last modification recorded in the git logs.

# This is based on the copyright script as part of deal.II

# Use only tracked files so generated files in build* directories are ignored.
# Keep the list NUL-delimited to handle filenames containing whitespace.
# TODO For the moment, do not check the license header of CMake related files,
# as the reuse annotate command always creates a new header, even though
# it should amend inplace.
# for Mac:
#while IFS= read -r -d '' file ; do
#  files+=("$file")
#done < <(git ls-files -z --full-name -- \
# otherwise:
mapfile -d '' files < <(git ls-files -z --full-name -- \
  ':(top,glob)**/*.cc' \
  ':(top,glob)**/*.h' \
  ':(top,glob)**/*.h.in' \
  ':(top,glob,exclude)contrib/**' \
  ':(top,glob,exclude)doc/modules/*.h' )

for i in "${files[@]}" ; do
  # get the last year this file was modified from the git log.
  # we don't want to see patches that just updated the copyright
  # year, so output the dates and log messages of the last 3
  # commits, throw away all that mention both the words
  # "update" and "copyright". also throw away the message of the
  # commit that changed the license header to the reuse style.
  # take the year of the first message that remains.
  #
  # (it should be enough to look at the last 2 messages since
  # ideally no two successive commits should have updated the
  # copyright year. let's err on the safe side and take the last
  # 3 commits.)
  last_year=`git log -n 3 --date=short --format="format:%cd %s" -- "$i" ':(top)' | \
             egrep -i -v "update.*copyright|copyright.*update|license.*header" | \
             head -n 1 | \
             perl -p -e 's/^(\d\d\d\d)-.*/\1/g;'`

  # get the first year this file was modified from the actual
  # file. this may predate the git log if the file was copied
  # from elsewhere
  first_year=`cat -- "../$i" | egrep 'Copyright \(C\) [0-9]{4}' | \
              perl -p -e "s/.*Copyright \(C\) (\d{4}).*/\1/g;"`

  # print a status message and update the header
  echo "Processing $i: ${first_year} - ${last_year}"
  if test ! "${first_year}" = "${last_year}" ; then
    reuse annotate --year="${first_year} - ${last_year}" --style="cpp"  --copyright="by the ASPECT authors."  --license="GPL-2.0-or-later" --copyright-prefix="spdx-string-c" --template=dealii "../$i"
  else
    reuse annotate --year="${first_year}" --style="cpp"  --copyright="by the ASPECT authors."  --license="GPL-2.0-or-later" --copyright-prefix="spdx-string-c" --template=dealii "../$i"
  fi

  # delete old format copyright statement if present
  perl -n -i.bak -e 'print unless m/\A\/\/ Copyright/' "../$i"
  # delete old copyright statement in the new format if present
  # The reuse annotate command will add a new copyright line if a copyright
  # in the new format is already present. There is an option to --merge-copyrights,
  # but this will write, e.g. "2025, 2026", instead of our format "2025-2026". 
  # Therefore we only keep the newest (first encountered) copyright statement.
  perl -0777 -i.bak -pe 'if (scalar(() = /^\/\/ SPDX-FileCopyrightText[^\n]*(?:\n|\z)/mg) > 1) { my $first = 1; s{^// SPDX-FileCopyrightText[^\n]*(?:\n|\z)}{$first-- ? $& : ""}mge }' "../$i"
done
