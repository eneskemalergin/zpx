# Writes one synthetic proteome tier and its truth, counted while it writes.
#
# engine=random|repeats makes records of `len` residues until the next record
# would pass `cap` bytes. Residues follow a fixed composition close to
# UniProtKB/Swiss-Prot's, drawn from a Park-Miller generator seeded with
# `seed`, so every machine writes the same bytes. Options: ambiguous=P puts
# each of B, J, X, Z, U, O at rate P; dupseq=P repeats an earlier sequence and
# dupid=P an earlier identifier at rate P; decoys=TAG makes every second record
# the previous sequence reversed, its identifier prefixed with TAG; letters=SET
# draws every residue after the first evenly from SET instead.
#
# engine=derive rewrites the FASTA it reads: form=crlf ends every line with
# CR LF, form=lowercase lowercases sequence lines, form=unwrapped puts each
# sequence on one line, form=decoys follows each record with its sequence
# reversed on one line, its identifier prefixed with rev_.
#
# The truth file holds key TAB value lines: records, residues,
# distinct_sequences, distinct_identifiers, tagged, and letter_A to letter_Z,
# all counted after the reading rules zpx documents (CR dropped, letters
# uppercased).

BEGIN {
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if (form == "decoys") o["decoys"] = "rev_"
    if (engine != "derive") generate()
}

function generate(t, i, kv, n_opt, opt) {
    split("A 825 R 553 N 406 D 545 C 137 Q 393 E 675 G 707 H 227 I 596 L 966 K 584 M 242 F 386 P 470 S 656 T 534 W 108 Y 292 V 687", t, " ")
    for (i = 1; i in t; i += 2) {
        n_aa++
        aa[n_aa] = t[i]
        total += t[i + 1]
        cum[n_aa] = total
    }
    n_opt = split(options, opt, ",")
    for (i = 1; i <= n_opt; i++) {
        split(opt[i], kv, "=")
        o[kv[1]] = kv[2]
    }
    x = seed % 2147483647
    if (x <= 0) x += 2147483646
    used = 0
    while (1) {
        number++
        if (o["decoys"] != "" && number % 2 == 0) {
            id = o["decoys"] prev_id
            seq = reverse(prev_seq)
        } else {
            id = sprintf("sh|SH%07d|%s_%d", number, toupper(name), number)
            if (o["dupid"] != "" && n_ids > 0 && rnd() < o["dupid"]) id = ids[int(rnd() * n_ids) + 1]
            if (o["dupseq"] != "" && n_pool > 0 && rnd() < o["dupseq"]) seq = pool[int(rnd() * n_pool) + 1]
            else seq = (engine == "repeats") ? low_complexity(len) : random_sequence(len)
        }
        header = ">" id " Synthetic protein " number
        bytes = length(header) + 1 + length(seq) + int((length(seq) + 59) / 60)
        if (used + bytes > cap) break
        print header > out
        for (p = 1; p <= length(seq); p += 60) print substr(seq, p, 60) > out
        used += bytes
        count(id, seq)
        prev_id = id
        prev_seq = seq
        if (n_pool < 1000) pool[++n_pool] = seq
        else pool[int(rnd() * 1000) + 1] = seq
        if (n_ids < 1000) ids[++n_ids] = id
    }
    close(out)
    report()
    exit
}

engine == "derive" && /^>/ {
    flush_record()
    header = $0
    id = substr($0, 2)
    sub(/[ \t].*/, "", id)
    seq = ""
    if (form == "crlf") printf "%s\r\n", $0 > out
    else print > out
    next
}
engine == "derive" {
    line = $0
    gsub(/[ \t\r]/, "", line)
    seq = seq toupper(line)
    if (form == "crlf") printf "%s\r\n", $0 > out
    else if (form == "lowercase") print tolower($0) > out
    else if (form == "unwrapped") pending = pending line
    else print > out
}
END {
    if (engine != "derive") exit
    flush_record()
    close(out)
    report()
}

function flush_record(rev, i) {
    if (header == "") return
    if (form == "unwrapped") {
        print pending > out
        pending = ""
    }
    count(id, seq)
    if (form == "decoys") {
        rev = ""
        for (i = length(seq); i >= 1; i--) rev = rev substr(seq, i, 1)
        printf ">rev_%s\n%s\n", substr(header, 2), rev > out
        count("rev_" id, rev)
    }
}
function rnd() {
    x = (x * 48271) % 2147483647
    return x / 2147483647
}
function residue(r, i) {
    if (o["ambiguous"] != "" && rnd() < 6 * o["ambiguous"]) return substr("BJXZUO", int(rnd() * 6) + 1, 1)
    if (o["letters"] != "") return substr(o["letters"], int(rnd() * length(o["letters"])) + 1, 1)
    r = rnd() * total
    for (i = 1; i <= n_aa; i++) if (r < cum[i]) return aa[i]
    return aa[n_aa]
}
# Built a line of 60 at a time: appending to a long string copies it, so one
# append per line keeps a titin-length sequence cheap.
function random_sequence(n, s, line, i) {
    s = ""
    line = "M"
    for (i = 2; i <= n; i++) {
        line = line residue()
        if (length(line) == 60) {
            s = s line
            line = ""
        }
    }
    return s line
}
# Runs of one kind each: poly-K, KR repeats, poly-Q, or ordinary residues.
function low_complexity(n, s, kind, run, i) {
    s = "M"
    while (length(s) < n) {
        kind = int(rnd() * 4)
        run = 5 + int(rnd() * 16)
        for (i = 0; i < run; i++) {
            if (kind == 0) s = s "K"
            else if (kind == 1) s = s substr("KR", i % 2 + 1, 1)
            else if (kind == 2) s = s "Q"
            else s = s residue()
        }
    }
    return substr(s, 1, n)
}
function reverse(s, r, i) {
    r = ""
    for (i = length(s); i >= 1; i--) r = r substr(s, i, 1)
    return r
}
function count(id, seq, i, c) {
    records++
    residues += length(seq)
    if (!(seq in seen_seq)) {
        seen_seq[seq] = 1
        distinct_seq++
    }
    if (!(id in seen_id)) {
        seen_id[id] = 1
        distinct_id++
    }
    if (o["decoys"] != "" && index(id, o["decoys"]) == 1) tagged++
    for (i = 1; i <= length(seq); i++) {
        c = substr(seq, i, 1)
        letter[c]++
    }
}
function report(i, c) {
    printf "records\t%d\nresidues\t%d\ndistinct_sequences\t%d\ndistinct_identifiers\t%d\ntagged\t%d\n", records, residues, distinct_seq, distinct_id, tagged > truth
    for (i = 1; i <= 26; i++) {
        c = substr(letters, i, 1)
        printf "letter_%s\t%d\n", c, letter[c] + 0 > truth
    }
    close(truth)
}
