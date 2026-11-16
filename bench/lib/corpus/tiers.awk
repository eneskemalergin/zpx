# Nested size tiers of one FASTA file, in two passes joined by a sort.
#
# mode=key reads FASTA and writes one line per record: a key, a tab, and the
# record's lines joined by \001. The key is the record's index times an odd
# 32-bit constant, modulo 2^32, so sorting by key spreads every prefix of the
# sorted order evenly over the whole file instead of taking its first records.
#
# mode=cut reads the sorted lines and writes each record, with its own line
# breaks, into every tier whose byte cap it still fits. A tier closes at the
# first record that would pass its cap, so each tier is a prefix of the next
# larger one. caps="tiny=1048576,xsmall=10485760" names the tiers smallest
# first; dir is where tier files go, as TIER.fasta.

BEGIN {
    FS = "\t"
    if (mode == "cut") {
        n = split(caps, parts, ",")
        for (t = 1; t <= n; t++) {
            split(parts[t], kv, "=")
            name[t] = kv[1]
            cap[t] = kv[2] + 0
            used[t] = 0
            open_[t] = 1
        }
    }
}

mode == "key" && /^>/ {
    if (rec != "") emit()
    rec = $0
    next
}
mode == "key" {
    rec = rec "\001" $0
    next
}
mode == "cut" {
    body = substr($0, index($0, "\t") + 1)
    gsub("\001", "\n", body)
    size = length(body) + 1
    for (t = 1; t <= n; t++) {
        if (!open_[t]) continue
        if (used[t] + size > cap[t]) {
            open_[t] = 0
            continue
        }
        print body > (dir "/" name[t] ".fasta")
        used[t] += size
    }
}

function emit() {
    printf "%d\t%s\n", (index_ * 2654435761) % 4294967296, rec
    index_++
}

END {
    if (mode == "key" && rec != "") emit()
    if (mode == "cut")
        for (t = 1; t <= n; t++) close(dir "/" name[t] ".fasta")
}
