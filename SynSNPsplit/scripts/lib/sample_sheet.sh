####################################################################################################################################################################
#### SynSNPsplit - helper (sourced by steps 04 and 05, not run directly)
#### lib/sample_sheet.sh
####
#### SCRIPT AIM:
#### Defines read_sample_sheet <samples.tsv>, which reads the tab-separated sample sheet and prints one line per sample:
####   sample<TAB>condition<TAB>unassigned_fraction
#### Columns are found by header name, so their order does not matter; empty fields (or "NA") are printed as "-".
#### Comment lines (#), blank lines and Windows line endings are handled.
####
#### Usage (inside a bash script):
####   source "$(dirname "$0")/lib/sample_sheet.sh"
####   read_sample_sheet samples.tsv
####
#### Note: step 03 (R) has its own reader with the same rules, plus checks on the r1 / r2 FASTQ paths.
####################################################################################################################################################################


read_sample_sheet() {
  awk -F'\t' '
    { sub(/\r$/, "") }
    /^[[:space:]]*#/ || /^[[:space:]]*$/ { next }
    !header {
      for (i = 1; i <= NF; i++) { h = $i; gsub(/^[ \t]+|[ \t]+$/, "", h); col[h] = i }
      if (!("sample" in col) || !("condition" in col)) {
        print "ERROR: sample sheet needs the columns sample and condition" > "/dev/stderr"; exit 2
      }
      header = 1; next
    }
    {
      s = $col["sample"]; c = $col["condition"]
      f = ("unassigned_fraction" in col) ? $col["unassigned_fraction"] : ""
      gsub(/^[ \t]+|[ \t]+$/, "", s); gsub(/^[ \t]+|[ \t]+$/, "", c); gsub(/^[ \t]+|[ \t]+$/, "", f)
      if (s == "") next
      if (c == "") c = "-"
      if (f == "" || f == "NA") f = "-"
      print s "\t" c "\t" f
    }' "$1"
}
