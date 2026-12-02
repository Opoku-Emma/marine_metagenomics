# Shared steps of the MMseqs2 database builds in setup/: the OX= taxid mapping and the standard-layout check (D16).
# Needs no config and no tool env (awk and od only); called by setup/build_uniprotkb.sh and build_custom_mmseqs_dbs.sh.

## === START: OX= taxid mapping === ##
# ox_taxid_mapping DB OUT_TSV: accession -> OX= taxid, read from the database's own headers (_h, NUL-separated) and
# keyed like its .lookup, so createtaxdb --tax-mapping-file joins every entry.
ox_taxid_mapping() {
    awk '{ sub(/^\0/, ""); if ($0 == "") next
           split($1, id, "|"); acc = (id[2] != "") ? id[2] : $1
           if (match($0, / OX=[0-9]+/)) print acc "\t" substr($0, RSTART + 4, RLENGTH - 4); else missing++ }
         END { if (missing) print missing " headers without OX=" > "/dev/stderr" }' \
        "${1}_h" > "$2"
}
## === END: OX= taxid mapping === ##

## === START: Standard layout check === ##
# check_standard_dbtype DB: the third byte of .dbtype holds the extended flags; anything but 00 (e.g. 0x08 GPU layout)
# breaks MetaEuk.
check_standard_dbtype() {
    if [[ "$(od -An -tx1 -j2 -N1 "${1}.dbtype" | tr -d ' ')" != "00" ]]; then
        echo "ERROR: $1 has extended dbtype flags set (GPU/compressed layout); MetaEuk cannot read it." >&2
        exit 1
    fi
}
## === END: Standard layout check === ##
