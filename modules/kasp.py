# Copyright (C) 2026 Zachary Kenneth Stewart

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import bisect, math, os, re, sys
from collections import Counter, deque

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from minimap2 import Minimap2, parse_cigar, query_to_ref_pos
from parsing import read_gz_file
from samtools import Samtools
from vcftopia import VCFTopia

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "M": "AC", "R": "AG", "W": "AT", "S": "CG", "Y": "CT", "K": "GT",
    "V": "ACG", "H": "ACT", "D": "AGT", "B": "CGT", "N": "ACGT",
}
BASES_TO_IUPAC = {frozenset(v): k for k, v in IUPAC.items() if k != "U"}
IUPAC_COMP = str.maketrans("ACGTMRWSYKVHDBN", "TGCAKYWSRMBDHVN")

BRACKET_RE = re.compile(r"\[([^\]]+)\]")
BARE_SLASH_RE = re.compile(r"([ACGTacgt-]+)/([ACGTacgt-]+)")
HOMOPOLYMER_RE = re.compile(r"([ACGT])\1*")
DINUC_REPEAT_RE = re.compile(r"([ACGT]{2})\1{2,}")

JUNCTION_K = 15 # flank bases each side of an allele used to call it


# ------------------------------------------------------------ sequence utils --

def iupac_seq(seq):
    '''
    Uppercases a sequence (replacing U with T) and retains IUPAC ambiguity
    codes; non-IUPAC alphabetic characters become N, and non-alphabetic
    characters are dropped.
    '''
    seq = seq.upper().replace("U", "T")
    return "".join(c if c in IUPAC else "N" for c in seq if c.isalpha())


def to_n(seq):
    '''
    Replaces any non-ACGT bases (such as IUPAC ambiguity codes) with N.
    '''
    return "".join(c if c in "ACGT" else "N" for c in seq)


def revcomp(seq):
    '''
    Returns the IUPAC-aware reverse complement of a DNA sequence.
    '''
    return seq[::-1].translate(IUPAC_COMP)


def iupac_regex(seq):
    '''
    Converts an IUPAC sequence into a regular expression string matching any
    compatible ACGT sequence.
    '''
    return "".join(IUPAC[c] if len(IUPAC[c]) == 1 else f"[{IUPAC[c]}]" for c in seq)


def allele_label(allele):
    '''
    Formats an allele for tabular output: '-' for empty, literal sequence if
    <= 10 bp, or 'ins<len>' for longer insertions.
    '''
    if allele == "":
        return "-"
    return allele if len(allele) <= 10 else f"ins{len(allele)}"


def short_allele(seq):
    '''
    Abbreviates alleles longer than 8 bp as '<Nbp>' for compact variant
    reporting.
    '''
    return seq if len(seq) <= 8 else f"<{len(seq)}bp>"


# ----------------------------------------------------------- marker parsing --

def parse_kasp_sequence(seq):
    '''
    Parses a KASP marker sequence containing a single variant notation
    ('[A/T]', '[W]', 'A/T', or an indel '[ACGTT/-]').

    Parameters:
        seq -- raw KASP marker sequence string
    Returns:
        (left, alleles, right, markerType) -- tuple of IUPAC-normalised left
        flank, two-element list of allele strings (indel alleles may be ''),
        IUPAC-normalised right flank, and 'snp' or 'indel'
    '''
    seq = seq.strip().replace(" ", "")
    brackets = BRACKET_RE.findall(seq)
    if len(brackets) > 1:
        raise ValueError("more than one [..] SNP")
    if brackets:
        m = BRACKET_RE.search(seq)
        inner = m.group(1).upper()
        left, right = seq[:m.start()], seq[m.end():]
        if "/" in inner:
            alleles = ["" if a.strip() in ("-", "") else iupac_seq(a) for a in inner.split("/")]
        elif len(inner) == 1 and inner in IUPAC:
            alleles = list(IUPAC[inner])
        else:
            raise ValueError(f"unrecognised SNP code [{inner}]")
    else:
        hits = list(BARE_SLASH_RE.finditer(seq))
        if len(hits) != 1:
            raise ValueError("no [..] SNP and not exactly one X/Y SNP")
        m = hits[0]
        a, b = m.group(1), m.group(2)
        if a[-1] == "-" or b[0] == "-":
            raise ValueError("bare X/Y form only supports SNPs; put indels in [..]")
        # The bare form is single-base: X/Y; extra letters belong to flanks.
        left = seq[:m.start()] + a[:-1]
        right = b[1:] + seq[m.end():]
        alleles = [a[-1].upper(), b[0].upper()]

    alleles = [a.replace("U", "T") for a in alleles]
    if len(alleles) != 2:
        raise ValueError(f"expected two alleles, got {'/'.join(alleles)}")
    if all(len(a) == 1 and a in "ACGT" for a in alleles):
        markerType = "snp"
    elif len(alleles[0]) != len(alleles[1]):
        markerType = "indel"
    else:
        raise ValueError(f"unsupported allele pair {'/'.join(alleles)}")
    return iupac_seq(left), alleles, iupac_seq(right), markerType


def read_markers(markersFile):
    '''
    Reads a tab-separated KASP markers file (header optional). Column 1 is the
    KASP sequence; optional columns 2 and 3 are a known scaffold and position.

    Parameters:
        markersFile -- path to markers TSV file (may be gzipped)
    Returns:
        (markers, skipped) -- list of marker dicts, and list of (lineNumber, reason)
                              tuples for unparsable non-header lines
    '''
    markers, skipped = [], []
    with read_gz_file(markersFile) as fileIn:
        for lineno, line in enumerate(fileIn, 1):
            if not line.strip():
                continue
            cols = line.rstrip("\n\r").split("\t")
            cols += [""] * (3 - len(cols))
            seq = cols[0]
            chrom = cols[1].strip()
            pos = cols[2].strip().replace(",", "")
            try:
                left, alleles, right, markerType = parse_kasp_sequence(seq)
            except ValueError as e:
                if lineno == 1:
                    continue # most likely a header line
                skipped.append((lineno, str(e)))
                continue

            marker = {
                "id": f"m{lineno:05d}",
                "line": lineno,
                "type": markerType,
                "left": left,
                "right": right,
                "alleles": alleles,
                "known_chrom": chrom if chrom and chrom.upper() not in {"NA", "N/A", ".", "-"} else None,
                "known_pos": int(pos) if pos.isdigit() else None,
            }
            # One query per allele for indels; SNPs need only one (first allele
            # at the SNP, so it scores like any other base).
            mids = alleles if markerType == "indel" else alleles[:1]
            marker["queries"] = [left + a + right for a in mids]
            marker["regions"] = [(len(left), len(left) + len(a)) for a in mids]
            markers.append(marker)
    return markers, skipped


def read_fasta(fastaFile, wanted=None):
    '''
    Reads sequences from a FASTA file (optionally gzipped) into a dictionary of
    uppercased strings keyed by sequence ID.

    Parameters:
        fastaFile -- path to FASTA file
        wanted -- optional set/collection of sequence IDs to load; loads all if None
    Returns:
        seqs -- dict mapping sequence ID to uppercase sequence string
    '''
    seqs, name, buf = {}, None, []
    with read_gz_file(fastaFile) as fileIn:
        for line in fileIn:
            if line.startswith(">"):
                if name is not None and (wanted is None or name in wanted):
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif wanted is None or name in wanted:
                buf.append(line.strip())
    if name is not None and (wanted is None or name in wanted):
        seqs[name] = "".join(buf).upper()
    return seqs


# ----------------------------------------------------------- marker mapping --

def sam_record_to_hit(record, marker, alleleIndex, passLabel):
    '''
    Converts a parsed SAM alignment record from minimap2 into a KASP marker hit
    dictionary with the marker's variant coordinate (and indel reference gap)
    derived directly from the CIGAR string.

    Parameters:
        record -- parsed SAM record dict from minimap2.parse_sam
        marker -- marker dict from read_markers
        alleleIndex -- 0-based index into marker["queries"] / marker["regions"]
        passLabel -- string label for the mapping pass (e.g. "default", "sensitive")
    Returns:
        hit -- marker hit dict
    '''
    query = marker["queries"][alleleIndex]
    a0, a1 = marker["regions"][alleleIndex]
    rev = record["strand"] == "-"
    lead = record["lead_hclip"]

    def rpos_of(i):
        j = (len(query) - 1 - i if rev else i) - lead
        return query_to_ref_pos(record["pos"], record["cigar"], j) if j >= 0 else None

    hit = {
        "id": marker["id"],
        "k": alleleIndex,
        "chrom": record["chrom"],
        "rpos": record["pos"],
        "cigar": record["cigar"],
        "strand": record["strand"],
        "mapq": record["mapq"],
        "aln_len": record["aln_len"],
        "primary": record["primary"],
        "pass": passLabel,
        "gap": None,
    }
    if marker["type"] == "snp":
        hit["pos"] = rpos_of(a0)
    else:
        pa, pb = rpos_of(a0 - 1), rpos_of(a1) # last left-flank base, first right
        if pa is not None and pb is not None:
            hit["pos"] = min(pa, pb)
            hit["gap"] = abs(pb - pa) - 1
        else:
            hit["pos"] = None
    return hit


def score_hit(marker, hit, genome):
    '''
    Scores a minimap2 hit in-place, setting hit["nm"] to the IUPAC-aware edit
    count outside the allele region and hit["rmap"] to a mapping of 1-based
    genome position -> forward-strand marker character along the alignment.
    '''
    query = marker["queries"][hit["k"]]
    a0, a1 = marker["regions"][hit["k"]]
    n = len(query)
    if hit["strand"] == "-":
        query = revcomp(query)
        s0, s1 = n - a1, n - a0
    else:
        s0, s1 = a0, a1

    chromSeq = genome[hit["chrom"]]
    qi, r, mm, rmap = 0, hit["rpos"] - 1, 0, {}
    for ln, op in parse_cigar(hit["cigar"]):
        if op in "M=X":
            for x in range(ln):
                idx = qi + x
                rmap[r + x + 1] = query[idx]
                if not (s0 <= idx < s1) and chromSeq[r + x] not in IUPAC.get(query[idx], "ACGT"):
                    mm += 1
            qi += ln
            r += ln
        elif op == "I":
            if not (qi < s1 and qi + ln > s0):
                mm += ln
            qi += ln
        elif op in "SH":
            qi += ln
        elif op in "DN":
            if not (s0 <= qi <= s1):
                mm += ln
            r += ln
    hit["nm"] = mm
    hit["rmap"] = rmap


def exact_search(marker, genome):
    '''
    IUPAC-aware exact search for a marker on both strands of every chromosome
    in the genome dictionary.
    '''
    L, R = marker["left"], marker["right"]
    if marker["type"] == "snp":
        mids = [f"[{''.join(marker['alleles'])}]"]
        rmids = [f"[{''.join(revcomp(a) for a in marker['alleles'])}]"]
    else:
        mids = [iupac_regex(a) for a in marker["alleles"]]
        rmids = [iupac_regex(revcomp(a)) for a in marker["alleles"]]

    hits = []
    for k in range(len(mids)):
        fwd = re.compile("(?=" + iupac_regex(L) + mids[k] + iupac_regex(R) + ")")
        rev = re.compile("(?=" + iupac_regex(revcomp(R)) + rmids[k] + iupac_regex(revcomp(L)) + ")")
        for chrom, seq in genome.items():
            for pat, strand, off in ((fwd, "+", len(L)), (rev, "-", len(R))):
                for mt in pat.finditer(seq):
                    s = mt.start()
                    query = marker["queries"][k] if strand == "+" else revcomp(marker["queries"][k])
                    hit = {
                        "id": marker["id"],
                        "k": k,
                        "chrom": chrom,
                        "strand": strand,
                        "mapq": ".",
                        "nm": 0,
                        "aln_len": len(query),
                        "primary": True,
                        "exact": True,
                        "pass": "exact",
                        "gap": None,
                        "rmap": {s + 1 + i: c for i, c in enumerate(query)},
                    }
                    if marker["type"] == "snp":
                        hit["pos"] = s + off + 1
                    else:
                        hit["pos"] = s + off
                        hit["gap"] = len(marker["alleles"][k])
                    hits.append(hit)
    return hits


def place_markers(markers, fastaFile, minimap2Exe=None, threads=1, useExact=True):
    '''
    Places KASP markers onto a reference genome using a two-pass minimap2
    alignment (default short-read settings, then sensitive -k 13 -w 3 for
    unmapped markers), optionally followed by an IUPAC-aware exact search for
    any markers still unmapped.

    Parameters:
        markers -- list of marker dicts from read_markers
        fastaFile -- path to reference genome FASTA
        minimap2Exe -- path to minimap2 executable (None to search PATH)
        threads -- number of threads for minimap2
        useExact -- whether to run the IUPAC-aware exact search fallback
    Returns:
        (hits, genome) -- dict mapping marker ID -> list of scored hit dicts,
                          and dict of loaded reference chromosome sequences
    '''
    byId = {m["id"]: m for m in markers}
    hits = {m["id"]: [] for m in markers}
    mm2 = Minimap2(fastaFile, exe=minimap2Exe, threads=threads)

    for label, extra in (("default", ()), ("sensitive", ("-k", "13", "-w", "3"))):
        todo = [m for m in markers if not hits[m["id"]]]
        if not todo:
            break
        if label == "sensitive":
            print(f"# {len(todo)} marker(s) unmapped; retrying with minimap2 -k 13 -w 3")
        queries = [
            (f"{m['id']}~{k}", to_n(q))
            for m in todo
            for k, q in enumerate(m["queries"])
        ]
        records = mm2.align_sequences(queries, preset="sr", secondary=True,
                                      maxSecondary=10, extraArgs=extra)
        for rec in records:
            mid, kStr = rec["qname"].rsplit("~", 1)
            k = int(kStr)
            hits[mid].append(sam_record_to_hit(rec, byId[mid], k, label))

    unmapped = [m for m in markers if not hits[m["id"]]]
    if unmapped and useExact:
        print(f"# {len(unmapped)} marker(s) unmapped by minimap2; trying IUPAC-aware exact search")
        genome = read_fasta(fastaFile)
        for m in unmapped:
            hits[m["id"]] = exact_search(m, genome)
    else:
        wantedChroms = {h["chrom"] for hs in hits.values() for h in hs}
        genome = read_fasta(fastaFile, wanted=wantedChroms)

    for hs in hits.values():
        for h in hs:
            if "cigar" in h:
                score_hit(byId[h["id"]], h, genome)

    return hits, genome


# ---------------------------------------------------------- VCF diagnostics --

def resolve_vcf_contig(vcfContigs, chrom, prefix=None):
    '''
    Matches a reference genome chromosome/scaffold name to a VCF contig name,
    either via an explicit prefix, direct match, or unique '#<chrom>' suffix
    (for pangenome contig names such as 'reference#0#scaffold_1').
    '''
    if prefix is not None:
        return prefix + chrom
    if chrom in vcfContigs:
        return chrom
    candidates = [c for c in vcfContigs if c.endswith("#" + chrom)]
    return candidates[0] if len(candidates) == 1 else None


def query_vcf_records(vcf, contig, lo, hi):
    '''
    Queries a VCFTopia object across contig:max(lo, 1)-hi and returns a list of
    non-nested variant record dicts (skipping records with INFO/LV > 0).
    '''
    records = []
    for variant in vcf.query(contig, (max(lo, 1), hi)):
        lv = variant.INFO.get("LV")
        if lv is not None and lv != 0:
            continue
        records.append({
            "pos": variant.POS,
            "ref": variant.REF,
            "alt": list(variant.ALT),
            "gts": VCFTopia.genotype_codes(variant),
        })
    return records


def compatible(base1, base2):
    '''
    Returns True if two IUPAC nucleotide codes share at least one ACGT base.
    '''
    return bool(set(IUPAC.get(base1, "ACGT")) & set(IUPAC.get(base2, "ACGT")))


def first_difference(conts):
    '''
    Returns the 1-based length needed before two allele continuation strings
    differ at an incompatible base, or None if they never diverge within their
    shared length.
    '''
    for j in range(min(len(c) for c in conts)):
        if not compatible(conts[0][j], conts[1][j]):
            return j + 1
    return None


def side_continuations(leftFlank, alleles, rightFlank):
    '''
    Returns left-primer and right-primer allele continuations up to JUNCTION_K
    bases: the left primer reads leftFlank -> allele -> rightFlank, and the
    right primer (on the forward strand, reversed) reads rightFlank <- allele
    <- leftFlank.
    '''
    return (
        ("L", [(a + rightFlank)[:JUNCTION_K] for a in alleles]),
        ("R", [(leftFlank + a)[::-1][:JUNCTION_K] for a in alleles]),
    )


def discriminating_sides(leftFlank, alleles, rightFlank):
    '''
    Returns the list of flank sides ('L' and/or 'R') from which the two alleles
    can be discriminated within JUNCTION_K bases.
    '''
    return [side for side, conts in side_continuations(leftFlank, alleles, rightFlank)
            if first_difference(conts)]


def call_haplotype(seq, leftFlank, alleles, rightFlank):
    '''
    Mimics KASP genotyping on a reconstructed haplotype sequence: an
    allele-specific primer runs from one flank up to the first base where the
    alleles differ. Each side that can discriminate within JUNCTION_K bases is
    tested; sides that cannot are skipped.

    Returns:
        (call, numSidesUsed) -- allele label, 'null', or '?', and count of
        discriminating sides evaluated
    '''
    lt, rh = leftFlank[-JUNCTION_K:], rightFlank[:JUNCTION_K]
    sideCalls = []
    for side, conts in side_continuations(leftFlank, alleles, rightFlank):
        j = first_difference(conts)
        if j is None:
            continue
        if side == "L":
            pats = [lt + c[:j] for c in conts]
        else:
            pats = [c[:j][::-1] + rh for c in conts]
        present = [allele_label(a) for a, pat in zip(alleles, pats)
                   if re.search(iupac_regex(pat), seq)]
        sideCalls.append(present[0] if len(present) == 1 else ("null" if not present else "?"))

    if not sideCalls:
        return "?", 0
    real = {c for c in sideCalls if c != "null"}
    if not real:
        return "null", len(sideCalls)
    return (real.pop() if len(real) == 1 else "?"), len(sideCalls)


def diagnose_marker(marker, hit, genome, vcf, vcfPrefix=None):
    '''
    Rebuilds each VCF sample's two haplotypes across a placed marker, predicts
    their KASP allele calls, evaluates whether the marker is diagnostic across
    the VCF samples, and catalogues any flanking or primer-risk variants.

    Parameters:
        marker -- marker dict from read_markers
        hit -- scored hit dict from place_markers
        genome -- dict of reference sequences
        vcf -- VCFTopia instance
        vcfPrefix -- optional prefix converting genome chrom names to VCF contigs
    Returns:
        result -- dict with keys 'calls', 'verdict', 'risk', 'flank'
    '''
    nSamples = len(vcf.samples)
    blank = {"calls": ["."] * nSamples, "verdict": ".", "risk": ".", "flank": "."}
    contig = resolve_vcf_contig(vcf.contigs, hit["chrom"], prefix=vcfPrefix)
    if contig is None or hit["pos"] is None:
        blank["verdict"] = "contig not in VCF" if contig is None else "no position"
        return blank

    fwd = hit["strand"] == "+"
    leftFlank, rightFlank = (marker["left"], marker["right"]) if fwd else (revcomp(marker["right"]), revcomp(marker["left"]))
    alleles = marker["alleles"] if fwd else [revcomp(a) for a in marker["alleles"]]
    isSnp = marker["type"] == "snp"
    if isSnp:
        t0 = t1 = hit["pos"]
        lo, hi = hit["pos"] - len(leftFlank), hit["pos"] + len(rightFlank)
    else:
        t0, t1 = hit["pos"], hit["pos"] + hit["gap"] + 1 # anchor .. first right-flank base
        lo, hi = hit["pos"] - len(leftFlank) + 1, hit["pos"] + hit["gap"] + len(rightFlank)

    recs = query_vcf_records(vcf, contig, lo - 10, hi + 10)

    def rend(r):
        return r["pos"] + len(r["ref"]) - 1

    def is_target(r):
        if r["pos"] <= t1 and rend(r) >= t0:
            return True
        isIndel = any(len(a) != len(r["ref"]) for a in r["alt"])
        return not isSnp and isIndel and r["pos"] <= t1 + 10 and rend(r) >= t0 - 10

    chromSeq = genome[hit["chrom"]]
    ws = max(1, min([lo - 10] + [r["pos"] for r in recs]))
    we = min(len(chromSeq), max([hi + 10] + [rend(r) for r in recs]))
    refseq = chromSeq[ws - 1:we]

    calls, pairs = [], []
    for si in range(nSamples):
        haps, missing, unphased = [[], []], False, 0
        for r in recs:
            gt = r["gts"][si]
            parts = re.split(r"[/|]", gt)
            if len(parts) == 1:
                parts *= 2
            if "." in parts:
                missing |= is_target(r)
                continue
            if parts[0] != parts[1] and "/" in gt:
                unphased += 1
            for hp in (0, 1):
                ai = int(parts[hp])
                if ai > 0:
                    alt = r["alt"][ai - 1]
                    if not (alt == "*" or alt.startswith("<")):
                        haps[hp].append((r["pos"], r["ref"], alt))
        if missing:
            calls.append("missing")
            pairs.append(None)
            continue

        hapCalls = []
        for hv in haps:
            seq, nxt = refseq, we + 1
            for p, ref, alt in sorted(hv, reverse=True):
                if p + len(ref) - 1 >= nxt:
                    continue # overlaps a variant already applied on this haplotype
                i = p - ws
                seq = seq[:i] + alt + seq[i + len(ref):]
                nxt = p
            hapCalls.append(call_haplotype(seq, leftFlank, alleles, rightFlank)[0])
        pair = sorted(hapCalls)
        pairs.append(pair)
        calls.append("/".join(pair) + (" (phase?)" if unphased > 1 else ""))

    names = vcf.samples
    if any(p is None for p in pairs):
        verdict = "missing genotype in " + ",".join(n for n, p in zip(names, pairs) if p is None)
    elif any("?" in p for p in pairs):
        verdict = "check: ambiguous allele call"
    else:
        het = [n for n, p in zip(names, pairs) if p[0] != p[1]]
        nulls = [n for n, p in zip(names, pairs) if "null" in p]
        if nulls:
            verdict = ("not diagnostic: null allele in " + ",".join(nulls) +
                       " (carriers score as the other allele only)")
        elif het:
            verdict = "not diagnostic: heterozygous in " + ",".join(het)
        elif len({p[0] for p in pairs}) > 1:
            verdict = "DIAGNOSTIC: homozygous for different alleles"
        else:
            verdict = "not diagnostic: same allele in all samples"

    sides = discriminating_sides(leftFlank, alleles, rightFlank)
    if len(sides) < 2:
        verdict += (" [alleles only separable from the " +
                    {"L": "left", "R": "right"}[sides[0]] + " side]" if sides
                    else " [alleles not separable within 15 bp: repeat?]")
    if not any(is_target(r) for r in recs):
        verdict += " [no VCF record at the marker allele]"

    flank, risk = [], 0
    for r in recs:
        if is_target(r):
            continue
        carried = []
        for gt in r["gts"]:
            carried += [int(x) for x in re.split(r"[/|]", gt) if x != "."]
        if not any(c > 0 for c in carried):
            continue
        p = r["pos"]
        if isSnp:
            off = p - hit["pos"]
        elif p <= hit["pos"]:
            off = p - (hit["pos"] + 1)
        elif p > hit["pos"] + hit["gap"]:
            off = p - (hit["pos"] + hit["gap"])
        else:
            off = None
        if off is not None and not fwd:
            off = -off

        flag = ""
        mc = hit["rmap"].get(p)
        if mc is not None:
            seqs = [r["ref"]] + r["alt"]
            snv = len(r["ref"]) == 1 and all(len(a) == 1 for a in r["alt"])
            bad = any(seqs[c][0] not in IUPAC.get(mc, "ACGT") for c in set(carried)) if snv else True
            if bad:
                flag = " PRIMER-RISK"
                risk += 1
            elif mc not in "ACGT":
                flag = " (IUPAC-marked)"
        else:
            flag = " (outside marker)"
        entry = f"{off:+d}" if off is not None else "in-allele"
        entry += f" {short_allele(r['ref'])}>{','.join(short_allele(a) for a in r['alt'])} [{','.join(r['gts'])}]{flag}"
        flank.append(entry)

    return {
        "calls": calls,
        "verdict": verdict,
        "risk": str(risk),
        "flank": "; ".join(flank) or ".",
    }


# ---------------------------------------------------------------------- CLI --

def kasp_check(args):
    '''
    Handles "kasp check" mode of variantopia. Places KASP markers on a
    reference genome and, when --vcf is provided, predicts per-sample allele
    calls and diagnostic verdicts.
    '''
    markers, skipped = read_markers(args.markersFile)
    for lineno, why in skipped:
        print(f"# [warn] line {lineno}: skipped ({why})")
    if not markers:
        raise ValueError(f"No parsable KASP markers found in '{args.markersFile}'")

    vcf = VCFTopia(args.vcfFile) if args.vcfFile is not None else None
    hits, genome = place_markers(
        markers,
        args.fastaFile,
        minimap2Exe=args.minimap2,
        threads=args.threads,
        useExact=not args.noExact,
    )

    cols = [
        "marker", "line", "type", "status", "chrom", "pos", "strand", "ref_base",
        "alleles_fwd", "ref_allele", "ref_gap", "method", "mapq", "mismatches", "aln_len",
        "n_hits", "known_chrom", "known_pos", "known_delta", "known_check",
    ]
    if vcf is not None:
        cols += [f"{s}_call" for s in vcf.samples] + ["verdict", "primer_risk_vars", "flank_variants"]

    summary = {}
    with open(args.outputFileName, "w") as fileOut:
        fileOut.write("\t".join(cols) + "\n")
        for m in markers:
            hs = sorted(hits[m["id"]], key=lambda h: (not h["primary"], h["pos"] is None, h["nm"]))
            kc, kp = m["known_chrom"], m["known_pos"]
            rows = (hs if args.allHits else hs[:1]) or [None]
            for i, h in enumerate(rows):
                diag = None
                if h is None:
                    status = "unmapped"
                    vals = ["."] * 11
                    delta, check = ".", ("unmapped" if kp else ".")
                else:
                    fwd = h["strand"] == "+"
                    alleles = m["alleles"] if fwd else [revcomp(a) for a in m["alleles"]]
                    ref, refAllele = ".", "."
                    if h["pos"] is not None:
                        ref = genome[h["chrom"]][h["pos"] - 1]
                        if m["type"] == "snp":
                            refAllele = ref if ref in alleles else f"other({ref})"
                        else:
                            match = [a for a in alleles if len(a) == h["gap"]]
                            refAllele = allele_label(match[0]) if match else f"other({h['gap']}bp)"
                    if i > 0:
                        status = "secondary"
                    elif h.get("exact"):
                        status = "ok_exact" if len(hs) == 1 else "multi_exact"
                    elif h["pos"] is None:
                        status = "snp_unaligned" if m["type"] == "snp" else "junction_unaligned"
                    elif isinstance(h["mapq"], int) and h["mapq"] < args.minMAPQ:
                        status = "multi"
                    elif h["nm"] > args.maxNM:
                        status = "poor"
                    else:
                        status = "ok"

                    vals = [
                        h["chrom"],
                        h["pos"] if h["pos"] is not None else ".",
                        h["strand"],
                        ref,
                        "/".join(allele_label(a) for a in alleles),
                        refAllele,
                        h["gap"] if h["gap"] is not None else ".",
                        h["pass"],
                        h["mapq"],
                        h["nm"],
                        h["aln_len"],
                    ]
                    if kp is None:
                        delta, check = ".", "."
                    elif h["pos"] is None:
                        delta, check = ".", "no_pos"
                    elif kc and kc != h["chrom"]:
                        delta, check = h["pos"] - kp, "diff_chrom"
                    else:
                        delta = h["pos"] - kp
                        check = "match" if abs(delta) <= args.window else "far"

                    if vcf is not None and i == 0:
                        diag = diagnose_marker(m, h, genome, vcf, vcfPrefix=args.vcfPrefix)

                if i == 0:
                    summary[status] = summary.get(status, 0) + 1
                    if kp is not None:
                        summary[f"known:{check}"] = summary.get(f"known:{check}", 0) + 1

                row = [
                    m["id"], m["line"], m["type"], status, *vals, len(hs),
                    kc or ".", kp if kp is not None else ".", delta, check,
                ]
                if vcf is not None:
                    d = diag or {"calls": ["."] * len(vcf.samples), "verdict": ".", "risk": ".", "flank": "."}
                    row += d["calls"] + [d["verdict"], d["risk"], d["flank"]]
                    if diag and diag["verdict"].startswith("DIAGNOSTIC"):
                        summary["vcf:diagnostic"] = summary.get("vcf:diagnostic", 0) + 1
                fileOut.write("\t".join(str(x) for x in row) + "\n")

    print(f"# {len(markers)} markers parsed, {len(skipped)} skipped")
    for k in sorted(summary):
        print(f"# {k}\t{summary[k]}")


# --------------------------------------------------------------- kasp design --

def parse_target_positions(positionArgs):
    '''
    Parses target genomic positions from inline 'chrom:pos' strings and/or
    TSV/BED files.

    Parameters:
        positionArgs -- list of strings (either 'chrom:pos' or file paths)
    Returns:
        targets -- list of dicts with keys 'name', 'chrom', 'pos'
    '''
    targets = []
    for item in positionArgs:
        if os.path.isfile(item):
            isBed = item.endswith(".bed") or item.endswith(".bed.gz")
            with read_gz_file(item) as fileIn:
                for lineno, line in enumerate(fileIn, 1):
                    s = line.strip()
                    if not s or s.startswith("#"):
                        continue
                    cols = s.split("\t") if "\t" in s else s.split()
                    if len(cols) < 2:
                        raise ValueError(f"Target position file '{item}' line {lineno} has fewer than 2 columns: '{s}'")
                    pos1Str = cols[1].replace(",", "")
                    if not pos1Str.isdigit():
                        if lineno == 1:
                            continue # header line
                        raise ValueError(f"Target position file '{item}' line {lineno} has non-integer position '{cols[1]}'")
                    chrom = cols[0]
                    pos1 = int(pos1Str)
                    if isBed or (len(cols) >= 4 and cols[2].replace(",", "").isdigit() and int(cols[2].replace(",", "")) >= pos1):
                        pos2 = int(cols[2].replace(",", ""))
                        pos = (pos1 + pos2) // 2 if pos2 > pos1 else max(1, pos1)
                        name = cols[3] if len(cols) >= 4 and cols[3] else f"{chrom}:{pos}"
                    else:
                        pos = pos1
                        name = cols[2] if len(cols) >= 3 and cols[2] else f"{chrom}:{pos}"
                    if pos < 1:
                        raise ValueError(f"Target position must be >= 1 in '{item}' line {lineno}")
                    targets.append({"name": name, "chrom": chrom, "pos": pos})
        else:
            if ":" not in item:
                raise ValueError(f"Target position '{item}' is neither an existing file nor 'chrom:pos'")
            chrom, posStr = item.rsplit(":", 1)
            posStr = posStr.replace(",", "")
            if not chrom or not posStr.isdigit() or int(posStr) < 1:
                raise ValueError(f"Invalid target position '{item}'; expected 'chrom:pos' with integer pos >= 1")
            pos = int(posStr)
            targets.append({"name": f"{chrom}:{pos}", "chrom": chrom, "pos": pos})
    if not targets:
        raise ValueError("No target genomic positions were found in -p")
    return targets


def resolve_sample_groups(vcfSamples, groupsFile=None):
    '''
    Resolves VCF sample indices belonging to Group 1 and Group 2.
    When groupsFile is None, the VCF must contain exactly two samples.

    Parameters:
        vcfSamples -- list of sample names from VCF header
        groupsFile -- optional two-column TSV mapping sample -> group ('1', '2', or '0')
    Returns:
        (group1Indices, group2Indices) -- tuple of lists of 0-based VCF sample indices
    '''
    sampleToIdx = {s: i for i, s in enumerate(vcfSamples)}
    if groupsFile is None:
        if len(vcfSamples) != 2:
            raise ValueError(
                f"VCF has {len(vcfSamples)} samples; specify --groups when the VCF does not contain exactly 2 samples."
            )
        return [0], [1]

    g1, g2 = [], []
    seen = set()
    with read_gz_file(groupsFile) as fileIn:
        for lineno, line in enumerate(fileIn, 1):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            cols = s.split("\t") if "\t" in s else s.split()
            if len(cols) < 2:
                raise ValueError(f"Groups file '{groupsFile}' line {lineno} must have 2 columns: '{s}'")
            sample, grp = cols[0], cols[1]
            if grp not in ("0", "1", "2"):
                if lineno == 1:
                    continue # header line
                raise ValueError(f"Groups file '{groupsFile}' line {lineno} has invalid group '{grp}'; expected 0, 1, or 2")
            if sample in seen:
                raise ValueError(f"Duplicate sample '{sample}' in groups file '{groupsFile}'")
            seen.add(sample)
            if grp == "0":
                continue
            if sample not in sampleToIdx:
                raise ValueError(f"Sample '{sample}' from --groups was not found in the VCF header")
            if grp == "1":
                g1.append(sampleToIdx[sample])
            else:
                g2.append(sampleToIdx[sample])

    if not g1 or not g2:
        raise ValueError(f"Groups file '{groupsFile}' must assign at least one VCF sample to group 1 and group 2")
    return g1, g2


def match_bams_to_samples(bamFiles, vcfSamples, activeIndices, samtools):
    '''
    Matches one or more indexed BAM files to VCF sample indices using @RG SM
    tags, with a fallback to matching BAM filename prefixes against VCF sample
    names.
    '''
    sampleToIdx = {s: i for i, s in enumerate(vcfSamples)}
    activeSet = set(activeIndices)
    matched = {}

    for bamFile in bamFiles:
        info = samtools.get_header_info(bamFile)
        idx = None
        for sm in info["samples"]:
            if sm in sampleToIdx:
                idx = sampleToIdx[sm]
                break
        if idx is None:
            base = os.path.basename(bamFile)
            cands = [i for s, i in sampleToIdx.items()
                     if base == s + ".bam" or base.startswith(s + ".")]
            if len(cands) == 1:
                idx = cands[0]
        if idx is None:
            print(f"# [warn] BAM '{bamFile}' could not be matched to any VCF sample (SM tags: {info['samples']}); ignoring")
            continue
        if idx not in activeSet:
            print(f"# [info] BAM '{bamFile}' matched excluded sample '{vcfSamples[idx]}'; ignoring")
            continue
        if idx in matched:
            raise ValueError(f"Multiple BAM files matched VCF sample '{vcfSamples[idx]}'")
        matched[idx] = {
            "bam": bamFile,
            "contigs": info["contigs"],
            "depths": samtools.estimate_contig_depths(bamFile),
        }
    return matched


def normalize_allele_pair(recPos, recRef, raw1, raw2):
    '''
    Trims common prefix and suffix bases from two allele strings at a VCF
    record, returning:
        (canonPos, a1, a2, sharedPref, sharedSuf, markerType)
    or None if the resulting pair is not a valid SNP or indel.
    '''
    if raw1 == raw2:
        return None
    if "*" in (raw1, raw2) or raw1.startswith("<") or raw2.startswith("<"):
        return None

    minLen = min(len(raw1), len(raw2))
    pref = 0
    while pref < minLen and raw1[pref] == raw2[pref]:
        pref += 1

    r1, r2 = raw1[pref:], raw2[pref:]
    suf = 0
    minRem = min(len(r1), len(r2))
    while suf < minRem and r1[len(r1) - 1 - suf] == r2[len(r2) - 1 - suf]:
        suf += 1

    a1 = r1[:len(r1) - suf] if suf else r1
    a2 = r2[:len(r2) - suf] if suf else r2
    sharedPref = raw1[:pref]
    sharedSuf = raw1[len(raw1) - suf:] if suf else ""

    if len(a1) == 1 and len(a2) == 1 and a1 in "ACGT" and a2 in "ACGT":
        mtype = "snp"
        canonPos = recPos + pref
    elif len(a1) != len(a2) and all(c in "ACGT" for c in a1 + a2):
        mtype = "indel"
        canonPos = recPos + pref - 1 if pref > 0 else recPos - 1
    else:
        return None

    return canonPos, a1, a2, sharedPref, sharedSuf, mtype


def gc_percent(seq):
    '''
    Computes GC percentage over unambiguous ACGT bases in seq.
    '''
    acgt = [c for c in seq if c in "ACGT"]
    if not acgt:
        return 0.0
    return 100.0 * sum(1 for c in acgt if c in "GC") / len(acgt)


def max_homopolymer(seq):
    '''
    Returns the length of the longest consecutive run of an identical ACGT base.
    '''
    return max((len(m.group(0)) for m in HOMOPOLYMER_RE.finditer(seq)), default=0)


def max_dinuc_repeat(seq):
    '''
    Returns the length (bp) of the longest dinucleotide tandem repeat (at least
    3 copies, e.g. ATATAT, excluding homopolymers), or 0 if none.
    '''
    best = 0
    for m in DINUC_REPEAT_RE.finditer(seq):
        unit = m.group(1)
        if unit[0] != unit[1]:
            ln = len(m.group(0))
            if ln > best:
                best = ln
    return best


def _gt_alleles(gt):
    '''
    Splits a VCF GT string into integer allele indices (or None for missing '.'),
    normalising haploid genotypes to diploid pairs.
    '''
    parts = re.split(r"[/|]", gt)
    if len(parts) == 1:
        parts = [parts[0], parts[0]]
    return [None if p == "." else int(p) for p in parts]


def _collect_flank_vcf_info(records, recStarts, recMaxEnds, candIdx, leftRefEnd, rightRefStart,
                            sharedPrefLen, sharedSufLen, maxFlank, activeIndices,
                            candRecPos, candRecEnd):
    '''
    Inspects all VCF records overlapping [leftRefEnd - maxFlank + 1, rightRefStart + maxFlank - 1]
    (excluding candIdx itself) and partitions them into:
      - targetOverlaps: set of sample indices carrying another record overlapping the target
      - flankSnvs: dict mapping 1-based ref pos -> {sampleIdx -> set of carried ACGT bases}
      - flankBarriers: dict mapping side ('L'/'R') -> dict of distance d -> {sampleIdx -> reason}
      - sampleExpectedBases: dict mapping sampleIdx -> dict of refPos -> set of allowed bases
    '''
    winStart = max(1, leftRefEnd - maxFlank + 1)
    winEnd = rightRefStart + maxFlank - 1
    hi = bisect.bisect_right(recStarts, winEnd)

    targetOverlaps = set()
    flankSnvs = {} # pos1 -> {si: set(bases)}
    flankBarriers = {"L": {}, "R": {}}
    sampleExpectedBases = {} # si -> {pos1: set(bases)}

    idx = hi - 1
    while idx >= 0 and recMaxEnds[idx] >= winStart:
        if idx != candIdx:
            r = records[idx]
            if r["end"] >= winStart and r["pos"] <= winEnd:
                refAlt = [r["ref"], *r["alt"]]
                isSnv = (len(r["ref"]) == 1 and all(len(a) == 1 and a in "ACGT" for a in r["alt"]))
                overlapsTarget = (r["pos"] <= candRecEnd and r["end"] >= candRecPos)

                for si in activeIndices:
                    alleles = _gt_alleles(r["gts"][si])
                    if any(a is None for a in alleles):
                        if overlapsTarget:
                            targetOverlaps.add(si)
                        continue
                    if not any(a > 0 for a in alleles):
                        continue
                    # This sample carries a non-ref allele at record r
                    if overlapsTarget:
                        targetOverlaps.add(si)
                        continue
                    carriedSeqs = [refAlt[a] for a in alleles if a < len(refAlt)]
                    if isSnv and all(s in "ACGT" for s in carriedSeqs):
                        p = r["pos"]
                        flankSnvs.setdefault(p, {})[si] = set(carriedSeqs)
                        sampleExpectedBases.setdefault(si, {}).setdefault(p, set()).update(carriedSeqs)
                    else:
                        # Indel, MNP, symbolic, or complex flanking variant
                        if r["pos"] <= leftRefEnd:
                            closest = min(r["end"], leftRefEnd)
                            d = sharedPrefLen + (leftRefEnd - closest + 1)
                            if 1 <= d <= maxFlank:
                                flankBarriers["L"].setdefault(d, {})[si] = "flank_indel"
                        if r["end"] >= rightRefStart:
                            closest = max(r["pos"], rightRefStart)
                            d = sharedSufLen + (closest - rightRefStart + 1)
                            if 1 <= d <= maxFlank:
                                flankBarriers["R"].setdefault(d, {})[si] = "flank_indel"
        idx -= 1

    return targetOverlaps, flankSnvs, flankBarriers, sampleExpectedBases


def _build_and_verify_candidate(cand, chromSeq, records, recStarts, recMaxEnds,
                                g1Indices, g2Indices, vcfSamples, bamInfo, bamPileups, args):
    '''
    Combines VCF flanking variants and BAM pileup metrics to adaptively derive
    left/right flank lengths in [minFlank, maxFlank], IUPAC-mask polymorphic
    flanking SNPs, apply sequence filters, and verify per-sample haplotype calls
    and suitability ratios.

    Returns an enriched candidate dict if it passes all filters, or None.
    '''
    chromLen = len(chromSeq)
    leftRefEnd = cand["left_ref_end"]
    rightRefStart = cand["right_ref_start"]
    sharedPref = cand["shared_pref"]
    sharedSuf = cand["shared_suf"]
    a1, a2 = cand["a1"], cand["a2"]
    g1IdxSet = set(g1Indices)
    g2IdxSet = set(g2Indices)
    allActive = g1Indices + g2Indices

    # Fail reasons accumulated per sample index
    failReasons = dict(cand["stage1_fails"])
    suitableSet = {si for si in allActive if si not in failReasons}

    def check_group_ratios():
        g1Ok = sum(1 for si in g1Indices if si not in failReasons)
        g2Ok = sum(1 for si in g2Indices if si not in failReasons)
        return (g1Ok / len(g1Indices) >= args.minSuitability and
                g2Ok / len(g2Indices) >= args.minSuitability)

    # Collect flanking VCF variants
    targetOverlaps, flankSnvs, barriers, sampleExpectedBases = _collect_flank_vcf_info(
        records, recStarts, recMaxEnds, cand["rec_idx"],
        leftRefEnd, rightRefStart, len(sharedPref), len(sharedSuf),
        args.maxFlank, list(suitableSet), cand["rec_pos"], cand["rec_end"],
    )

    for si in targetOverlaps:
        failReasons.setdefault(si, "target_overlap")
    if not check_group_ratios():
        return None
    suitableSet = {si for si in allActive if si not in failReasons}

    # Add BAM-derived barriers and target/window-level BAM checks
    bamStatsPerSample = {}
    for si in list(suitableSet):
        if si not in bamInfo:
            continue
        wp = bamPileups.get((si, cand["cand_id"]))
        if wp is None:
            failReasons[si] = "bam:no_contig"
            continue
        meanMapq = wp.mean_mapq
        clipFrac = wp.clip_frac
        if meanMapq < args.minBamMAPQ:
            failReasons[si] = "bam:low_mapq"
            continue
        if clipFrac > args.maxClipFrac:
            failReasons[si] = "bam:high_clip"
            continue

        bamContig = cand["bam_contigs"].get(si)
        avgDepth = bamInfo[si]["depths"].get(bamContig, 0.0)
        maxDepth = (avgDepth * args.maxDepthMult) if (args.maxDepthMult > 0 and avgDepth > 0) else 0.0

        # Check target site itself in BAM
        if cand["type"] == "snp":
            tPos = cand["pos"]
            tIdx = tPos - wp.start
            tDepth = wp.depth[tIdx] if 0 <= tIdx < wp.length else 0
            expectedBase = a1 if si in g1IdxSet else a2
            if tDepth < args.minDepth:
                failReasons[si] = "bam:target_low_depth"
                continue
            if maxDepth > 0 and tDepth > maxDepth:
                failReasons[si] = "bam:target_high_depth"
                continue
            if wp.position_uncalled_frac(tPos, {expectedBase}) >= args.maxAltFrac:
                failReasons[si] = "bam:target_impure"
                continue
        else:
            # For indels, verify adequate depth on the anchor base
            anchorPos = max(1, cand["pos"])
            aIdx = anchorPos - wp.start
            aDepth = wp.depth[aIdx] if 0 <= aIdx < wp.length else 0
            if aDepth < args.minDepth:
                failReasons[si] = "bam:target_low_depth"
                continue
            if maxDepth > 0 and aDepth > maxDepth:
                failReasons[si] = "bam:target_high_depth"
                continue

        # Scan left and right reference flank positions for per-base BAM barriers
        expMap = sampleExpectedBases.get(si, {})
        for side in ("L", "R"):
            sharedLen = len(sharedPref) if side == "L" else len(sharedSuf)
            maxRefSteps = max(0, args.maxFlank - sharedLen)
            for step in range(1, maxRefSteps + 1):
                p = (leftRefEnd - step + 1) if side == "L" else (rightRefStart + step - 1)
                if p < 1 or p > chromLen:
                    break
                d = sharedLen + step
                wIdx = p - wp.start
                dep = wp.depth[wIdx] if 0 <= wIdx < wp.length else 0
                if dep < args.minDepth:
                    barriers[side].setdefault(d, {})[si] = "bam:low_depth"
                elif maxDepth > 0 and dep > maxDepth:
                    barriers[side].setdefault(d, {})[si] = "bam:high_depth"
                else:
                    allowed = expMap.get(p, {chromSeq[p - 1]})
                    if wp.position_uncalled_frac(p, allowed) >= args.maxAltFrac:
                        barriers[side].setdefault(d, {})[si] = "bam:uncalled_var"

        bamStatsPerSample[si] = {"wp": wp, "max_depth": maxDepth, "avg_depth": avgDepth, "exp_map": expMap}

    if not check_group_ratios():
        return None

    # Enforce hard barriers within minFlank (marks affected samples as failed)
    for side in ("L", "R"):
        for d in range(1, args.minFlank + 1):
            for si, reason in barriers[side].get(d, {}).items():
                failReasons.setdefault(si, reason)
    if not check_group_ratios():
        return None
    suitableSet = {si for si in allActive if si not in failReasons}

    # Build adaptive flanks in [minFlank, maxFlank] for left and right sides
    flankSeqs = {}
    flankSnpCounts = {}
    coreSnpCounts = {}
    flankRefSpans = {}

    for side in ("L", "R"):
        shared = sharedPref if side == "L" else sharedSuf
        sharedLen = len(shared)
        if any(c not in "ACGT" for c in shared):
            return None

        builtChars = list(reversed(shared)) if side == "L" else list(shared)
        snpCount = 0
        coreSnps = 0
        maxRefSteps = max(0, args.maxFlank - sharedLen)
        usedRefSteps = 0

        for step in range(1, maxRefSteps + 1):
            d = sharedLen + step
            p = (leftRefEnd - step + 1) if side == "L" else (rightRefStart + step - 1)
            if p < 1 or p > chromLen:
                break
            refBase = chromSeq[p - 1]
            if refBase not in "ACGT":
                break

            # Beyond minFlank, stop before any barrier affecting any suitable sample
            if d > args.minFlank:
                if any(si in suitableSet for si in barriers[side].get(d, {})):
                    break

            # Determine consensus or IUPAC base across all currently suitable samples
            snvAtPos = flankSnvs.get(p)
            if snvAtPos:
                bases = set()
                for si in suitableSet:
                    if si in snvAtPos:
                        bases.update(snvAtPos[si])
                    else:
                        bases.add(refBase)
                code = BASES_TO_IUPAC.get(frozenset(bases), "N")
            else:
                code = refBase

            if code == "N":
                break

            isPoly = code not in "ACGT"
            if isPoly:
                if snpCount + 1 > args.maxFlankSNPs:
                    break
                snpCount += 1
                if d <= args.clearFlank:
                    coreSnps += 1

            builtChars.append(code)
            usedRefSteps = step

        if len(builtChars) < args.minFlank:
            return None

        flankSeqs[side] = "".join(reversed(builtChars)) if side == "L" else "".join(builtChars)
        flankSnpCounts[side] = snpCount
        coreSnpCounts[side] = coreSnps
        if side == "L":
            flankRefSpans["L"] = (leftRefEnd - usedRefSteps + 1, leftRefEnd)
        else:
            flankRefSpans["R"] = (rightRefStart, rightRefStart + usedRefSteps - 1)

    leftSeq, rightSeq = flankSeqs["L"], flankSeqs["R"]

    # Sequence biology filters
    sides = discriminating_sides(leftSeq, [a1, a2], rightSeq)
    if not sides:
        return None
    hasClearDiscSide = (("L" in sides and coreSnpCounts["L"] == 0) or
                        ("R" in sides and coreSnpCounts["R"] == 0))
    if not hasClearDiscSide:
        return None

    gcL = gc_percent(leftSeq)
    gcR = gc_percent(rightSeq)
    if not (args.minGC <= gcL <= args.maxGC and args.minGC <= gcR <= args.maxGC):
        return None

    innerL = leftSeq[-30:]
    innerR = rightSeq[:30]
    if (max_homopolymer(innerL + a1 + innerR) > args.maxHomopolymer or
            max_homopolymer(innerL + a2 + innerR) > args.maxHomopolymer):
        return None

    # Full VCF haplotype round-trip verification (using kasp check's call_haplotype)
    lo = flankRefSpans["L"][0]
    hi = flankRefSpans["R"][1]
    subHi = bisect.bisect_right(recStarts, hi + 10)
    localRecs = []
    idx = subHi - 1
    while idx >= 0 and recMaxEnds[idx] >= lo - 10:
        r = records[idx]
        if r["end"] >= lo - 10 and r["pos"] <= hi + 10:
            localRecs.append(r)
        idx -= 1

    ws = max(1, min([lo - 10] + [r["pos"] for r in localRecs]))
    we = min(chromLen, max([hi + 10] + [r["end"] for r in localRecs]))
    refWindow = chromSeq[ws - 1:we]
    label1, label2 = allele_label(a1), allele_label(a2)

    for si in list(suitableSet):
        haps = [[], []]
        for r in localRecs:
            parts = _gt_alleles(r["gts"][si])
            if any(p is None for p in parts):
                continue
            for hp in (0, 1):
                ai = parts[hp]
                if ai > 0:
                    alt = r["alt"][ai - 1]
                    if not (alt == "*" or alt.startswith("<")):
                        haps[hp].append((r["pos"], r["ref"], alt))
        hapCalls = []
        for hv in haps:
            seq, nxt = refWindow, we + 1
            for p, ref, alt in sorted(hv, reverse=True):
                if p + len(ref) - 1 >= nxt:
                    continue
                offset = p - ws
                seq = seq[:offset] + alt + seq[offset + len(ref):]
                nxt = p
            hapCalls.append(call_haplotype(seq, leftSeq, [a1, a2], rightSeq)[0])

        expectedLabel = label1 if si in g1IdxSet else label2
        if hapCalls[0] != expectedLabel or hapCalls[1] != expectedLabel:
            if "null" in hapCalls:
                failReasons[si] = "null_allele"
            elif "?" in hapCalls:
                failReasons[si] = "ambiguous_call"
            else:
                failReasons[si] = f"call:{hapCalls[0]}/{hapCalls[1]}"

    if not check_group_ratios():
        return None

    # Final per-group suitability and BAM summary across the final trimmed window
    g1Ok = sum(1 for si in g1Indices if si not in failReasons)
    g2Ok = sum(1 for si in g2Indices if si not in failReasons)
    g1Total, g2Total = len(g1Indices), len(g2Indices)
    g1Ratio = g1Ok / g1Total
    g2Ratio = g2Ok / g2Total
    overallOk = g1Ok + g2Ok
    overallTotal = g1Total + g2Total
    overallRatio = overallOk / overallTotal

    # Summarise BAM stats across suitable BAM-checked samples over [lo, hi]
    bamMinDeps, bamMeanDeps, bamMapqs, bamClips = [], [], [], []
    bamMaxUncalleds, bamDepthRatios, bamDepthLogDevs = [], [], []
    for si, binfo in bamStatsPerSample.items():
        if si in failReasons:
            continue
        wp = binfo["wp"]
        minD, meanD, _ = wp.subwindow_depth_stats(lo, hi)
        bamMinDeps.append(minD)
        bamMeanDeps.append(meanD)
        bamMapqs.append(wp.mean_mapq)
        bamClips.append(wp.clip_frac)
        avgDepth = binfo["avg_depth"]
        if avgDepth > 0 and meanD > 0:
            ratio = meanD / avgDepth
            bamDepthRatios.append(ratio)
            bamDepthLogDevs.append(abs(math.log2(ratio)))

        # Compute worst uncalled pileup fraction across the final trimmed flanks (+ SNP target)
        expMap = binfo["exp_map"]
        worstUf = 0.0
        for p in range(flankRefSpans["L"][0], flankRefSpans["L"][1] + 1):
            uf = wp.position_uncalled_frac(p, expMap.get(p, {chromSeq[p - 1]}))
            if uf > worstUf:
                worstUf = uf
        for p in range(flankRefSpans["R"][0], flankRefSpans["R"][1] + 1):
            uf = wp.position_uncalled_frac(p, expMap.get(p, {chromSeq[p - 1]}))
            if uf > worstUf:
                worstUf = uf
        if cand["type"] == "snp":
            tPos = cand["pos"]
            expectedBase = a1 if si in g1IdxSet else a2
            uf = wp.position_uncalled_frac(tPos, {expectedBase})
            if uf > worstUf:
                worstUf = uf
        bamMaxUncalleds.append(worstUf)

    fullHp = max(max_homopolymer(leftSeq + a1 + rightSeq), max_homopolymer(leftSeq + a2 + rightSeq))
    fullDinuc = max(max_dinuc_repeat(leftSeq + a1 + rightSeq), max_dinuc_repeat(leftSeq + a2 + rightSeq))

    if g1Ratio == 1.0 and g2Ratio == 1.0:
        diagGroups = "group1,group2"
    elif g1Ratio == 1.0:
        diagGroups = "group1 (partial: group2)"
    elif g2Ratio == 1.0:
        diagGroups = "group2 (partial: group1)"
    else:
        diagGroups = "partial: group1,group2"

    failedList = [f"{vcfSamples[si]}({failReasons[si]})" for si in allActive if si in failReasons]
    bracket = f"[{a1 or '-'}/{a2 or '-'}]"
    kaspSeq = f"{leftSeq}{bracket}{rightSeq}"

    return {
        **cand,
        "left": leftSeq,
        "right": rightSeq,
        "kasp_sequence": kaspSeq,
        "group1_allele": label1,
        "group2_allele": label2,
        "group1_suitable": f"{g1Ok}/{g1Total}",
        "group1_ratio": g1Ratio,
        "group2_suitable": f"{g2Ok}/{g2Total}",
        "group2_ratio": g2Ratio,
        "overall_suitable": f"{overallOk}/{overallTotal}",
        "overall_ratio": overallRatio,
        "diagnostic_groups": diagGroups,
        "failed_samples": "; ".join(failedList) if failedList else ".",
        "left_len": len(leftSeq),
        "right_len": len(rightSeq),
        "flank_snps": flankSnpCounts["L"] + flankSnpCounts["R"],
        "core_snps": coreSnpCounts["L"] + coreSnpCounts["R"],
        "disc_sides": ",".join(sides),
        "n_disc_sides": len(sides),
        "gc_left": gcL,
        "gc_right": gcR,
        "max_homopolymer": fullHp,
        "max_dinuc_repeat": fullDinuc,
        "bam_min_depth": str(min(bamMinDeps)) if bamMinDeps else ".",
        "bam_mean_depth": f"{sum(bamMeanDeps) / len(bamMeanDeps):.1f}" if bamMeanDeps else ".",
        "bam_depth_ratio": f"{sum(bamDepthRatios) / len(bamDepthRatios):.2f}" if bamDepthRatios else ".",
        "bam_mean_mapq": f"{sum(bamMapqs) / len(bamMapqs):.1f}" if bamMapqs else ".",
        "bam_max_clip_frac": f"{max(bamClips):.3f}" if bamClips else ".",
        "bam_max_uncalled_frac": f"{max(bamMaxUncalleds):.3f}" if bamMaxUncalleds else ".",
        "bam_min_depth_val": min(bamMinDeps) if bamMinDeps else 0,
        "bam_mean_mapq_val": (sum(bamMapqs) / len(bamMapqs)) if bamMapqs else 60.0,
        "bam_max_clip_val": max(bamClips) if bamClips else 0.0,
        "bam_max_uncalled_val": max(bamMaxUncalleds) if bamMaxUncalleds else 0.0,
        "bam_depth_log_dev": max(bamDepthLogDevs) if bamDepthLogDevs else 0.0,
    }


def _candidate_rank_key(c):
    '''
    Sorting key prioritising per-group suitability, cleaner flanks (with SNP
    preferred over indel), and then proximity to the target genomic position.
    '''
    meanGc = 0.5 * (c["gc_left"] + c["gc_right"])
    return (
        -min(c["group1_ratio"], c["group2_ratio"]),
        -c["overall_ratio"],
        c["core_snps"],
        -c["n_disc_sides"],
        c["flank_snps"],
        0 if c["type"] == "snp" else 1,
        c["dist_bp"],
        -(c["left_len"] + c["right_len"]),
        abs(meanGc - 50.0),
    )


def _count_distinct_loci(records, mergeDist=50):
    '''
    Deduplicates minimap2 SAM records (e.g. from the two allele queries of an
    indel) into distinct genomic loci, returning (nLoci, bestRecord).
    '''
    if not records:
        return 0, None
    loci = []
    best = None
    for r in records:
        if best is None or (not r["primary"] < (not best["primary"])) or (
                r["primary"] == best["primary"] and r["mapq"] > best["mapq"]):
            best = r
        found = False
        for loc in loci:
            if loc[0] == r["chrom"] and abs(loc[1] - r["pos"]) <= mergeDist:
                found = True
                break
        if not found:
            loci.append((r["chrom"], r["pos"]))
    return len(loci), best


def _verify_uniqueness_batch(candidates, fastaFile, extraGenomes, minMAPQ, minimap2Exe, threads):
    '''
    Batch-aligns candidate KASP sequences against the primary reference genome
    and any extra genomes via minimap2. Returns the subset of candidates that
    map uniquely to their expected coordinate on fastaFile (n_loci == 1,
    mapq >= minMAPQ) and to at most one locus (mapq >= minMAPQ if hit) on every
    extra genome.
    '''
    if not candidates:
        return []

    def build_queries(candList):
        queries = []
        for c in candList:
            mids = [c["a1"], c["a2"]] if c["type"] == "indel" else [c["a1"]]
            for k, mid in enumerate(mids):
                queries.append((f"{c['cand_id']}~{k}", to_n(c["left"] + mid + c["right"])))
        return queries

    # Primary reference genome uniqueness check
    mmRef = Minimap2(fastaFile, exe=minimap2Exe, threads=threads)
    refRecords = mmRef.align_sequences(build_queries(candidates), preset="sr",
                                       secondary=True, maxSecondary=10)
    byCand = {c["cand_id"]: [] for c in candidates}
    for rec in refRecords:
        cid = rec["qname"].rsplit("~", 1)[0]
        if cid in byCand:
            byCand[cid].append(rec)

    passedRef = []
    for c in candidates:
        recs = byCand[c["cand_id"]]
        nLoci, best = _count_distinct_loci(recs)
        if nLoci != 1 or best is None:
            continue
        if best["chrom"] != c["chrom"]:
            continue
        expectedStart = c["pos"] - c["left_len"]
        if abs(best["pos"] - expectedStart) > max(20, len(c["a1"]) + len(c["a2"])):
            continue
        if best["mapq"] < minMAPQ:
            continue
        c["ref_mapq"] = best["mapq"]
        c["ref_hits"] = nLoci
        c["min_genome_mapq"] = best["mapq"]
        c["extra_missing"] = 0
        c["extra_checks"] = []
        passedRef.append(c)

    if not extraGenomes or not passedRef:
        for c in passedRef:
            c["extra_genomes_check"] = "."
        return passedRef

    # Extra genomes uniqueness checks
    surviving = passedRef
    for extraFa in extraGenomes:
        if not surviving:
            break
        label = os.path.basename(extraFa)
        mmExtra = Minimap2(extraFa, exe=minimap2Exe, threads=threads)
        extraRecs = mmExtra.align_sequences(build_queries(surviving), preset="sr",
                                            secondary=True, maxSecondary=10)
        exByCand = {c["cand_id"]: [] for c in surviving}
        for rec in extraRecs:
            cid = rec["qname"].rsplit("~", 1)[0]
            if cid in exByCand:
                exByCand[cid].append(rec)

        nextSurviving = []
        for c in surviving:
            nLoci, best = _count_distinct_loci(exByCand[c["cand_id"]])
            if nLoci > 1:
                continue
            if nLoci == 1 and best["mapq"] < minMAPQ:
                continue
            if nLoci == 1:
                summary = f"{label}:1(mq={best['mapq']})"
                if best["mapq"] < c["min_genome_mapq"]:
                    c["min_genome_mapq"] = best["mapq"]
            else:
                summary = f"{label}:0"
                c["extra_missing"] += 1
                c["min_genome_mapq"] = 0
            c["extra_checks"].append(summary)
            nextSurviving.append(c)
        surviving = nextSurviving

    for c in surviving:
        c["extra_genomes_check"] = "; ".join(c["extra_checks"]) if c["extra_checks"] else "."
    return surviving


def _select_spaced(candidates, numMarkers, minSpacing):
    '''
    Greedily selects up to numMarkers candidates (assumed pre-sorted in rank
    order) enforcing at least minSpacing bp between chosen marker positions.
    '''
    chosen = []
    for c in candidates:
        if all(abs(c["pos"] - prev["pos"]) >= minSpacing for prev in chosen):
            chosen.append(c)
            if len(chosen) >= numMarkers:
                break
    return chosen


def kasp_design(args):
    '''
    Handles "kasp design" mode of variantopia. Searches around requested
    genomic positions in a VCF to design diagnostic KASP markers with adaptive
    IUPAC-masked flanks, optional BAM-level read verification, and multi-genome
    minimap2 uniqueness filtering.
    '''
    targets = parse_target_positions(args.positions)
    vcf = VCFTopia(args.vcfFile)
    g1Indices, g2Indices = resolve_sample_groups(vcf.samples, groupsFile=args.groupsFile)
    allActive = g1Indices + g2Indices
    print(f"# Group 1 ({len(g1Indices)}): {', '.join(vcf.samples[i] for i in g1Indices)}")
    print(f"# Group 2 ({len(g2Indices)}): {', '.join(vcf.samples[i] for i in g2Indices)}")

    # Match optional BAMs to active VCF samples
    samtools = Samtools(exe=args.samtools, threads=args.threads) if args.bamFiles else None
    bamInfo = match_bams_to_samples(args.bamFiles, vcf.samples, allActive, samtools) if args.bamFiles else {}
    if bamInfo:
        bamNames = [vcf.samples[i] for i in allActive if i in bamInfo]
        vcfOnlyNames = [vcf.samples[i] for i in allActive if i not in bamInfo]
        print(f"# BAM-verified samples ({len(bamNames)}): {', '.join(bamNames)}")
        if vcfOnlyNames:
            print(f"# VCF/assembly-only samples ({len(vcfOnlyNames)}): {', '.join(vcfOnlyNames)}")

    # Normalise target chromosome names against reference FASTA headers
    wantedChroms = set()
    for t in targets:
        wantedChroms.add(t["chrom"])
        if "#" in t["chrom"]:
            wantedChroms.add(t["chrom"].rsplit("#", 1)[-1])
    genome = read_fasta(args.fastaFile, wanted=wantedChroms)

    for t in targets:
        if t["chrom"] not in genome:
            suffix = t["chrom"].rsplit("#", 1)[-1] if "#" in t["chrom"] else None
            if suffix and suffix in genome:
                t["chrom"] = suffix
            else:
                raise ValueError(f"Target chromosome '{t['chrom']}' not found in reference FASTA '{args.fastaFile}'")
        if t["pos"] > len(genome[t["chrom"]]):
            raise ValueError(
                f"Target position {t['chrom']}:{t['pos']} exceeds chromosome length ({len(genome[t['chrom']])})"
            )

    # Stage 1: query VCF windows once per target and collect VCF-suitable candidates
    targetData = []
    stage1Candidates = []
    candCounter = 0

    for tIdx, t in enumerate(targets):
        chrom = t["chrom"]
        chromLen = len(genome[chrom])
        vcfContig = resolve_vcf_contig(vcf.contigs, chrom, prefix=args.vcfPrefix)
        if vcfContig is None:
            print(f"# [warn] target '{t['name']}': chromosome '{chrom}' not found in VCF; skipping")
            targetData.append({"target": t, "records": [], "starts": [], "maxEnds": [], "stage1": []})
            continue

        qLo = max(1, t["pos"] - args.maxDist - args.maxFlank - 10)
        qHi = min(chromLen, t["pos"] + args.maxDist + args.maxFlank + 10)
        records = []
        for variant in vcf.query(vcfContig, (qLo, qHi)):
            lv = variant.INFO.get("LV")
            if lv is not None and lv != 0:
                continue
            records.append({
                "pos": variant.POS,
                "end": variant.POS + len(variant.REF) - 1,
                "ref": variant.REF,
                "alt": list(variant.ALT),
                "gts": VCFTopia.genotype_codes(variant),
                "conflict": variant.INFO.get("CONFLICT") is not None,
            })

        records.sort(key=lambda r: (r["pos"], r["end"]))
        recStarts = [r["pos"] for r in records]
        recMaxEnds = []
        curMax = 0
        for r in records:
            if r["end"] > curMax:
                curMax = r["end"]
            recMaxEnds.append(curMax)

        tStage1 = []
        searchLo = max(1, t["pos"] - args.maxDist)
        searchHi = min(chromLen, t["pos"] + args.maxDist)

        for rIdx, r in enumerate(records):
            if r["pos"] < searchLo or r["pos"] > searchHi:
                continue
            if r["conflict"]:
                continue
            refAlt = [r["ref"], *r["alt"]]

            # Tally homozygous alleles per group
            g1Counts, g2Counts = Counter(), Counter()
            g1Parsed, g2Parsed = {}, {}
            for si in g1Indices:
                als = _gt_alleles(r["gts"][si])
                g1Parsed[si] = als
                if None not in als and als[0] == als[1] and als[0] < len(refAlt):
                    aSeq = refAlt[als[0]]
                    if aSeq != "*" and not aSeq.startswith("<"):
                        g1Counts[als[0]] += 1
            for si in g2Indices:
                als = _gt_alleles(r["gts"][si])
                g2Parsed[si] = als
                if None not in als and als[0] == als[1] and als[0] < len(refAlt):
                    aSeq = refAlt[als[0]]
                    if aSeq != "*" and not aSeq.startswith("<"):
                        g2Counts[als[0]] += 1

            if not g1Counts or not g2Counts:
                continue
            a1Idx, g1Hom = g1Counts.most_common(1)[0]
            a2Idx, g2Hom = g2Counts.most_common(1)[0]
            if a1Idx == a2Idx:
                continue
            if g1Hom / len(g1Indices) < args.minSuitability or g2Hom / len(g2Indices) < args.minSuitability:
                continue

            norm = normalize_allele_pair(r["pos"], r["ref"], refAlt[a1Idx], refAlt[a2Idx])
            if norm is None:
                continue
            canonPos, a1Seq, a2Seq, sharedPref, sharedSuf, mtype = norm
            if mtype not in args.variantTypes:
                continue
            if mtype == "indel":
                indelDiff = abs(len(a1Seq) - len(a2Seq))
                if not (args.minIndelLen <= indelDiff <= args.maxIndelLen):
                    continue

            leftRefEnd = r["pos"] - 1
            rightRefStart = r["end"] + 1
            if leftRefEnd < max(0, args.minFlank - len(sharedPref)):
                continue
            if chromLen - rightRefStart + 1 < max(0, args.minFlank - len(sharedSuf)):
                continue

            stage1Fails = {}
            for si, als in g1Parsed.items():
                if None in als:
                    stage1Fails[si] = "missing"
                elif als[0] != als[1]:
                    stage1Fails[si] = "het"
                elif als[0] != a1Idx:
                    stage1Fails[si] = "other_allele"
            for si, als in g2Parsed.items():
                if None in als:
                    stage1Fails[si] = "missing"
                elif als[0] != als[1]:
                    stage1Fails[si] = "het"
                elif als[0] != a2Idx:
                    stage1Fails[si] = "other_allele"

            candCounter += 1
            cand = {
                "cand_id": f"c{candCounter:06d}",
                "target_idx": tIdx,
                "target_name": t["name"],
                "chrom": chrom,
                "pos": canonPos,
                "dist_bp": abs(canonPos - t["pos"]),
                "type": mtype,
                "a1": a1Seq,
                "a2": a2Seq,
                "shared_pref": sharedPref,
                "shared_suf": sharedSuf,
                "rec_idx": rIdx,
                "rec_pos": r["pos"],
                "rec_end": r["end"],
                "left_ref_end": leftRefEnd,
                "right_ref_start": rightRefStart,
                "stage1_fails": stage1Fails,
                "bam_contigs": {},
            }
            tStage1.append(cand)
            stage1Candidates.append(cand)

        targetData.append({
            "target": t,
            "records": records,
            "starts": recStarts,
            "maxEnds": recMaxEnds,
            "stage1": tStage1,
        })

    print(f"# Stage 1 (VCF): {len(stage1Candidates)} diagnostic candidate(s) across {len(targets)} target(s)")

    # Stage 2: batched BAM pileups across all Stage 1 candidates (one samtools call per BAM)
    bamPileups = {}
    if bamInfo and stage1Candidates:
        for si, binfo in bamInfo.items():
            contigWins = {}
            for c in stage1Candidates:
                if si in c["stage1_fails"]:
                    continue
                bContig = resolve_vcf_contig(binfo["contigs"], c["chrom"], prefix=args.vcfPrefix)
                if bContig is None:
                    continue
                c["bam_contigs"][si] = bContig
                wStart = max(1, c["left_ref_end"] - args.maxFlank + 1)
                wEnd = min(len(genome[c["chrom"]]), c["right_ref_start"] + args.maxFlank - 1)
                contigWins.setdefault(bContig, []).append((c["cand_id"], wStart, wEnd))
            samplePileups = samtools.pileup_windows(binfo["bam"], contigWins)
            for cid, wp in samplePileups.items():
                bamPileups[(si, cid)] = wp

    # Build adaptive flanks, apply BAM + sequence + haplotype filters, and rank per target
    stage2ByTarget = []
    totalStage2 = 0
    for td in targetData:
        chrom = td["target"]["chrom"]
        chromSeq = genome[chrom]
        passed = []
        for c in td["stage1"]:
            built = _build_and_verify_candidate(
                c, chromSeq, td["records"], td["starts"], td["maxEnds"],
                g1Indices, g2Indices, vcf.samples, bamInfo, bamPileups, args,
            )
            if built is not None:
                passed.append(built)
        passed.sort(key=_candidate_rank_key)
        stage2ByTarget.append(passed)
        totalStage2 += len(passed)

    print(f"# Stage 2 (flanks/BAM/haplotypes): {totalStage2} candidate(s) passed filters")

    # Stage 3: batched multi-genome minimap2 uniqueness verification
    # Verify a generous top shortlist first, expanding only for targets that still need more markers.
    verifiedByTarget = [[] for _ in targets]
    cursorByTarget = [0] * len(targets)
    batchSize = max(args.numMarkers * 8, 25)

    while True:
        toVerify = []
        for tIdx, pool in enumerate(stage2ByTarget):
            if len(_select_spaced(verifiedByTarget[tIdx], args.numMarkers, args.minSpacing)) >= args.numMarkers:
                continue
            start = cursorByTarget[tIdx]
            if start >= len(pool):
                continue
            end = min(len(pool), start + batchSize)
            toVerify.extend(pool[start:end])
            cursorByTarget[tIdx] = end
        if not toVerify:
            break
        uniquePassed = _verify_uniqueness_batch(
            toVerify, args.fastaFile, args.extraGenomes,
            args.minMAPQ, args.minimap2, args.threads,
        )
        for c in uniquePassed:
            verifiedByTarget[c["target_idx"]].append(c)

    # Final selection and output
    cols = [
        "kasp_sequence", "chrom", "pos", "target", "rank", "dist_bp", "type",
        "group1_allele", "group2_allele",
        "group1_suitable", "group1_ratio", "group2_suitable", "group2_ratio",
        "overall_suitable", "overall_ratio", "diagnostic_groups", "failed_samples",
        "left_len", "right_len", "flank_snps", "core_snps", "disc_sides",
        "gc_left", "gc_right",
        "bam_min_depth", "bam_mean_depth", "bam_mean_mapq", "bam_max_clip_frac",
        "ref_mapq", "ref_hits", "extra_genomes_check",
    ]

    totalWritten = 0
    targetsWithDesigns = 0
    with open(args.outputFileName, "w") as fileOut:
        fileOut.write("\t".join(cols) + "\n")
        for tIdx, td in enumerate(targetData):
            tName = td["target"]["name"]
            verified = sorted(verifiedByTarget[tIdx], key=_candidate_rank_key)
            chosen = _select_spaced(verified, args.numMarkers, args.minSpacing)
            if chosen:
                targetsWithDesigns += 1
            else:
                print(f"# [warn] target '{tName}': no suitable markers found within {args.maxDist} bp")
            for rank, c in enumerate(chosen, 1):
                row = [
                    c["kasp_sequence"], c["chrom"], c["pos"], tName, rank, c["dist_bp"], c["type"],
                    c["group1_allele"], c["group2_allele"],
                    c["group1_suitable"], f"{c['group1_ratio']:.3f}",
                    c["group2_suitable"], f"{c['group2_ratio']:.3f}",
                    c["overall_suitable"], f"{c['overall_ratio']:.3f}",
                    c["diagnostic_groups"], c["failed_samples"],
                    c["left_len"], c["right_len"], c["flank_snps"], c["core_snps"], c["disc_sides"],
                    f"{c['gc_left']:.1f}", f"{c['gc_right']:.1f}",
                    c["bam_min_depth"], c["bam_mean_depth"], c["bam_mean_mapq"], c["bam_max_clip_frac"],
                    c["ref_mapq"], c["ref_hits"], c["extra_genomes_check"],
                ]
                fileOut.write("\t".join(str(x) for x in row) + "\n")
                totalWritten += 1

    print(f"# Designed {totalWritten} marker(s) across {targetsWithDesigns}/{len(targets)} target(s)")


# ----------------------------------------------------------- kasp autodesign --

def _autodesign_rank_key(c, chromLen):
    '''
    Whole-genome ranking key for 'kasp autodesign', breaking ties within and
    across chromosomes using diagnostic suitability, flank cleanliness (SNP >
    indel), multi-genome mapping specificity, BAM read-level perfection,
    primer-friendly sequence composition, and interior chromosomal position.
    '''
    gcDev = max(abs(c["gc_left"] - 47.5), abs(c["gc_right"] - 47.5)) + abs(c["gc_left"] - c["gc_right"])
    return (
        -min(c["group1_ratio"], c["group2_ratio"]),
        -c["overall_ratio"],
        c["core_snps"],
        -c["n_disc_sides"],
        c["flank_snps"],
        0 if c["type"] == "snp" else 1,
        c.get("extra_missing", 0),
        -c.get("min_genome_mapq", 60),
        round(c["bam_max_uncalled_val"], 4),
        round(c["bam_max_clip_val"], 4),
        -round(c["bam_mean_mapq_val"], 2),
        round(c["bam_depth_log_dev"], 3),
        -c["bam_min_depth_val"],
        -(c["left_len"] + c["right_len"]),
        c["max_homopolymer"],
        c["max_dinuc_repeat"],
        round(gcDev, 2),
        -min(c["pos"], chromLen - c["pos"]),
        c["pos"],
    )


def _act_gts_to_full_gts(actGts, allActive, nSamples):
    '''
    Converts compact active-sample genotype tuples (a0, a1, phased) back into
    full VCF-order GT strings for downstream haplotype verification.
    '''
    gts = ["./."] * nSamples
    for idx, si in enumerate(allActive):
        a0, a1, phased = actGts[idx]
        sep = "|" if phased else "/"
        s0 = "." if a0 < 0 else str(a0)
        s1 = "." if a1 < 0 else str(a1)
        gts[si] = f"{s0}{sep}{s1}"
    return gts


def _prefilter_vcf_candidate(cand, windowRecs, chromSeq, n1, n2, args):
    '''
    Fast VCF+FASTA pre-filter run during Stage 1 streaming scan. Checks
    adaptive VCF-only flanks, discriminating sides, GC%, homopolymers, and
    dinucleotide repeats without touching BAMs or minimap2.

    Returns (stage1ScoreTuple, localRecsCompact) if the candidate passes, or None.
    '''
    chromLen = len(chromSeq)
    leftRefEnd = cand["left_ref_end"]
    rightRefStart = cand["right_ref_start"]
    sharedPref = cand["shared_pref"]
    sharedSuf = cand["shared_suf"]
    a1, a2 = cand["a1"], cand["a2"]
    winLo = max(1, leftRefEnd - args.maxFlank - 10)
    winHi = min(chromLen, rightRefStart + args.maxFlank + 10)
    candRecPos, candRecEnd = cand["rec_pos"], cand["rec_end"]
    candStreamIdx = cand["stream_idx"]

    nTotal = n1 + n2
    failActive = set(cand["stage1_fail_active"])
    suitableActive = [i for i in range(nTotal) if i not in failActive]

    def ratios_ok():
        g1Ok = sum(1 for i in range(n1) if i not in failActive)
        g2Ok = sum(1 for i in range(n1, nTotal) if i not in failActive)
        return (g1Ok / n1 >= args.minSuitability and g2Ok / n2 >= args.minSuitability)

    flankSnvs = {}
    barriers = {"L": {}, "R": {}}
    localRecs = []

    for r in windowRecs:
        if r["end"] < winLo or r["pos"] > winHi:
            continue
        localRecs.append(r)
        if r["stream_idx"] == candStreamIdx:
            continue
        refAlt = [r["ref"], *r["alt"]]
        isSnv = (len(r["ref"]) == 1 and all(len(a) == 1 and a in "ACGT" for a in r["alt"]))
        overlapsTarget = (r["pos"] <= candRecEnd and r["end"] >= candRecPos)
        actGts = r["act_gts"]

        for ai in suitableActive:
            g0, g1, _ = actGts[ai]
            if g0 < 0 or g1 < 0:
                if overlapsTarget:
                    failActive.add(ai)
                continue
            if g0 == 0 and g1 == 0:
                continue
            if overlapsTarget:
                failActive.add(ai)
                continue
            if isSnv and g0 < len(refAlt) and g1 < len(refAlt):
                b0, b1 = refAlt[g0], refAlt[g1]
                if b0 in "ACGT" and b1 in "ACGT":
                    flankSnvs.setdefault(r["pos"], {})[ai] = {b0, b1}
                    continue
            if r["pos"] <= leftRefEnd:
                closest = min(r["end"], leftRefEnd)
                d = len(sharedPref) + (leftRefEnd - closest + 1)
                if 1 <= d <= args.maxFlank:
                    barriers["L"].setdefault(d, set()).add(ai)
            if r["end"] >= rightRefStart:
                closest = max(r["pos"], rightRefStart)
                d = len(sharedSuf) + (closest - rightRefStart + 1)
                if 1 <= d <= args.maxFlank:
                    barriers["R"].setdefault(d, set()).add(ai)

    for side in ("L", "R"):
        for d in range(1, args.minFlank + 1):
            bSet = barriers[side].get(d)
            if bSet:
                failActive.update(bSet)
    if not ratios_ok():
        return None
    suitableSet = {i for i in range(nTotal) if i not in failActive}

    flankSeqs, flankSnps, coreSnps = {}, {}, {}
    for side in ("L", "R"):
        shared = sharedPref if side == "L" else sharedSuf
        sharedLen = len(shared)
        if any(c not in "ACGT" for c in shared):
            return None
        built = list(reversed(shared)) if side == "L" else list(shared)
        nSnps = 0
        nCore = 0
        maxRefSteps = max(0, args.maxFlank - sharedLen)
        for step in range(1, maxRefSteps + 1):
            d = sharedLen + step
            p = (leftRefEnd - step + 1) if side == "L" else (rightRefStart + step - 1)
            if p < 1 or p > chromLen:
                break
            refBase = chromSeq[p - 1]
            if refBase not in "ACGT":
                break
            if d > args.minFlank:
                bSet = barriers[side].get(d)
                if bSet and (bSet & suitableSet):
                    break
            snvAtPos = flankSnvs.get(p)
            if snvAtPos:
                bases = set()
                for ai in suitableSet:
                    if ai in snvAtPos:
                        bases.update(snvAtPos[ai])
                    else:
                        bases.add(refBase)
                code = BASES_TO_IUPAC.get(frozenset(bases), "N")
            else:
                code = refBase
            if code == "N":
                break
            if code not in "ACGT":
                if nSnps + 1 > args.maxFlankSNPs:
                    break
                nSnps += 1
                if d <= args.clearFlank:
                    nCore += 1
            built.append(code)
        if len(built) < args.minFlank:
            return None
        flankSeqs[side] = "".join(reversed(built)) if side == "L" else "".join(built)
        flankSnps[side] = nSnps
        coreSnps[side] = nCore

    leftSeq, rightSeq = flankSeqs["L"], flankSeqs["R"]
    sides = discriminating_sides(leftSeq, [a1, a2], rightSeq)
    if not sides:
        return None
    if not (("L" in sides and coreSnps["L"] == 0) or ("R" in sides and coreSnps["R"] == 0)):
        return None

    gcL, gcR = gc_percent(leftSeq), gc_percent(rightSeq)
    if not (args.minGC <= gcL <= args.maxGC and args.minGC <= gcR <= args.maxGC):
        return None

    innerL, innerR = leftSeq[-30:], rightSeq[:30]
    if (max_homopolymer(innerL + a1 + innerR) > args.maxHomopolymer or
            max_homopolymer(innerL + a2 + innerR) > args.maxHomopolymer):
        return None

    fullHp = max(max_homopolymer(leftSeq + a1 + rightSeq), max_homopolymer(leftSeq + a2 + rightSeq))
    fullDinuc = max(max_dinuc_repeat(leftSeq + a1 + rightSeq), max_dinuc_repeat(leftSeq + a2 + rightSeq))

    g1Ratio = sum(1 for i in range(n1) if i not in failActive) / n1
    g2Ratio = sum(1 for i in range(n1, nTotal) if i not in failActive) / n2
    overallRatio = (nTotal - len(failActive)) / nTotal
    gcDev = max(abs(gcL - 47.5), abs(gcR - 47.5)) + abs(gcL - gcR)

    scoreKey = (
        -min(g1Ratio, g2Ratio),
        -overallRatio,
        coreSnps["L"] + coreSnps["R"],
        -len(sides),
        flankSnps["L"] + flankSnps["R"],
        0 if cand["type"] == "snp" else 1,
        -(len(leftSeq) + len(rightSeq)),
        fullHp,
        fullDinuc,
        round(gcDev, 2),
        -min(cand["pos"], chromLen - cand["pos"]),
        cand["pos"],
    )
    return scoreKey, localRecs


def _scan_chrom_autodesign(vcf, vcfContig, chrom, chromSeq, g1Indices, g2Indices,
                           nSamples, args, candStartId):
    '''
    Streams a single chromosome's VCF records once in constant memory,
    pre-filtering diagnostic candidates against VCF+FASTA flank rules and
    returning a spatially diverse shortlist of up to args.shortlist candidates
    along with their local VCF record windows.
    '''
    chromLen = len(chromSeq)
    allActive = g1Indices + g2Indices
    n1, n2 = len(g1Indices), len(g2Indices)
    nTotal = n1 + n2
    pad = args.maxFlank + 10
    vtypes = set(args.variantTypes)

    window = deque()
    pending = deque()
    bestByBin = {} # (pos // 1000) -> (scoreKey, cand, localRecs)
    streamIdx = 0
    candCounter = candStartId
    totalDiag = 0

    def flush_ready(cutoffPos):
        while pending and (cutoffPos is None or pending[0]["right_ref_start"] + pad < cutoffPos):
            cand = pending.popleft()
            res = _prefilter_vcf_candidate(cand, window, chromSeq, n1, n2, args)
            if res is not None:
                scoreKey, localRecs = res
                binKey = cand["pos"] // 1000
                prev = bestByBin.get(binKey)
                if prev is None or scoreKey < prev[0]:
                    bestByBin[binKey] = (scoreKey, cand, localRecs)

        if pending:
            minNeeded = pending[0]["left_ref_end"] - pad
        elif cutoffPos is not None:
            minNeeded = cutoffPos - 2 * pad - 50
        else:
            minNeeded = None

        if minNeeded is not None:
            while window and window[0]["end"] < minNeeded:
                window.popleft()

    for variant in vcf.query(vcfContig):
        lv = variant.INFO.get("LV")
        if lv is not None and lv != 0:
            continue

        pos = variant.POS
        ref = variant.REF
        end = pos + len(ref) - 1
        alt = list(variant.ALT)
        gts = variant.genotypes
        actGts = []
        for si in allActive:
            g = gts[si]
            actGts.append((g[0], g[0], False) if len(g) == 2 else (g[0], g[1], bool(g[2])))

        streamIdx += 1
        rec = {
            "stream_idx": streamIdx,
            "pos": pos,
            "end": end,
            "ref": ref,
            "alt": alt,
            "act_gts": actGts,
        }
        window.append(rec)

        # Flush any pending candidates whose right flank window is now complete
        if pending and pending[0]["right_ref_start"] + pad < pos:
            flush_ready(pos)
        elif not pending and len(window) > 64:
            minKeep = pos - 2 * pad - 50
            while window and window[0]["end"] < minKeep:
                window.popleft()

        # Quick Stage-1 diagnosticity check (avoiding INFO.get("CONFLICT") until needed)
        refAltLen = 1 + len(alt)
        g1Counts, g2Counts = Counter(), Counter()
        for i in range(n1):
            a0, a1, _ = actGts[i]
            if a0 >= 0 and a0 == a1 and a0 < refAltLen:
                g1Counts[a0] += 1
        if not g1Counts:
            continue
        for i in range(n1, nTotal):
            a0, a1, _ = actGts[i]
            if a0 >= 0 and a0 == a1 and a0 < refAltLen:
                g2Counts[a0] += 1
        if not g2Counts:
            continue

        a1Idx, g1Hom = g1Counts.most_common(1)[0]
        a2Idx, g2Hom = g2Counts.most_common(1)[0]
        if a1Idx == a2Idx:
            continue
        if g1Hom / n1 < args.minSuitability or g2Hom / n2 < args.minSuitability:
            continue
        if variant.INFO.get("CONFLICT") is not None:
            continue

        refAlt = [ref, *alt]
        norm = normalize_allele_pair(pos, ref, refAlt[a1Idx], refAlt[a2Idx])
        if norm is None:
            continue
        canonPos, a1Seq, a2Seq, sharedPref, sharedSuf, mtype = norm
        if mtype not in vtypes:
            continue
        if mtype == "indel":
            indelDiff = abs(len(a1Seq) - len(a2Seq))
            if not (args.minIndelLen <= indelDiff <= args.maxIndelLen):
                continue

        leftRefEnd = pos - 1
        rightRefStart = end + 1
        if leftRefEnd < max(0, args.minFlank - len(sharedPref)):
            continue
        if chromLen - rightRefStart + 1 < max(0, args.minFlank - len(sharedSuf)):
            continue

        stage1Fails = {}
        stage1FailActive = set()
        for i in range(n1):
            a0, a1, _ = actGts[i]
            if a0 < 0 or a1 < 0:
                stage1Fails[allActive[i]] = "missing"
                stage1FailActive.add(i)
            elif a0 != a1:
                stage1Fails[allActive[i]] = "het"
                stage1FailActive.add(i)
            elif a0 != a1Idx:
                stage1Fails[allActive[i]] = "other_allele"
                stage1FailActive.add(i)
        for i in range(n1, nTotal):
            a0, a1, _ = actGts[i]
            if a0 < 0 or a1 < 0:
                stage1Fails[allActive[i]] = "missing"
                stage1FailActive.add(i)
            elif a0 != a1:
                stage1Fails[allActive[i]] = "het"
                stage1FailActive.add(i)
            elif a0 != a2Idx:
                stage1Fails[allActive[i]] = "other_allele"
                stage1FailActive.add(i)

        totalDiag += 1
        candCounter += 1
        pending.append({
            "cand_id": f"a{candCounter:06d}",
            "stream_idx": streamIdx,
            "chrom": chrom,
            "pos": canonPos,
            "dist_bp": 0,
            "type": mtype,
            "a1": a1Seq,
            "a2": a2Seq,
            "shared_pref": sharedPref,
            "shared_suf": sharedSuf,
            "rec_pos": pos,
            "rec_end": end,
            "left_ref_end": leftRefEnd,
            "right_ref_start": rightRefStart,
            "stage1_fails": stage1Fails,
            "stage1_fail_active": stage1FailActive,
            "bam_contigs": {},
        })

    # Flush any remaining pending candidates at chromosome end
    flush_ready(None)

    # Select spatially diverse top shortlist (spread across chromosome first, backfill if needed)
    rankedBins = sorted(bestByBin.values(), key=lambda x: x[0])
    wideSpace = max(1000, chromLen // max(args.shortlist * 4, 1))
    picked = []
    pickedIds = set()
    for entry in rankedBins:
        pos = entry[1]["pos"]
        if all(abs(pos - p[1]["pos"]) >= wideSpace for p in picked):
            picked.append(entry)
            pickedIds.add(entry[1]["cand_id"])
            if len(picked) >= args.shortlist:
                break
    if len(picked) < args.shortlist:
        for entry in rankedBins:
            if entry[1]["cand_id"] not in pickedIds:
                picked.append(entry)
                pickedIds.add(entry[1]["cand_id"])
                if len(picked) >= args.shortlist:
                    break

    # Convert local VCF records to full format only for the final shortlisted candidates
    shortlist = []
    for _, cand, localCompact in picked:
        fullRecs = []
        candRecIdx = 0
        for rIdx, lr in enumerate(localCompact):
            if lr["stream_idx"] == cand["stream_idx"]:
                candRecIdx = rIdx
            fullRecs.append({
                "pos": lr["pos"],
                "end": lr["end"],
                "ref": lr["ref"],
                "alt": lr["alt"],
                "gts": _act_gts_to_full_gts(lr["act_gts"], allActive, nSamples),
            })
        starts = [r["pos"] for r in fullRecs]
        maxEnds = []
        cur = 0
        for r in fullRecs:
            if r["end"] > cur:
                cur = r["end"]
            maxEnds.append(cur)
        cand["rec_idx"] = candRecIdx
        cand["local_records"] = fullRecs
        cand["local_starts"] = starts
        cand["local_max_ends"] = maxEnds
        shortlist.append(cand)

    return shortlist, totalDiag, len(bestByBin), candCounter


def kasp_autodesign(args):
    '''
    Handles "kasp autodesign" mode of variantopia. Scans chromosomes across the
    genome to discover the highest-quality diagnostic KASP marker(s) per
    chromosome, verifies them with optional BAM pileups and multi-genome
    minimap2 uniqueness checks, and ranks chromosomes from best to worst.
    '''
    vcf = VCFTopia(args.vcfFile)
    g1Indices, g2Indices = resolve_sample_groups(vcf.samples, groupsFile=args.groupsFile)
    allActive = g1Indices + g2Indices
    print(f"# Group 1 ({len(g1Indices)}): {', '.join(vcf.samples[i] for i in g1Indices)}")
    print(f"# Group 2 ({len(g2Indices)}): {', '.join(vcf.samples[i] for i in g2Indices)}")

    # Match optional BAMs to active VCF samples
    samtools = Samtools(exe=args.samtools, threads=args.threads) if args.bamFiles else None
    bamInfo = match_bams_to_samples(args.bamFiles, vcf.samples, allActive, samtools) if args.bamFiles else {}
    if bamInfo:
        bamNames = [vcf.samples[i] for i in allActive if i in bamInfo]
        vcfOnlyNames = [vcf.samples[i] for i in allActive if i not in bamInfo]
        print(f"# BAM-verified samples ({len(bamNames)}): {', '.join(bamNames)}")
        if vcfOnlyNames:
            print(f"# VCF/assembly-only samples ({len(vcfOnlyNames)}): {', '.join(vcfOnlyNames)}")

    # Load genome sequences for selected chromosomes
    wanted = set(args.chroms) if args.chroms else None
    genome = read_fasta(args.fastaFile, wanted=wanted)
    if args.chroms:
        missing = [c for c in args.chroms if c not in genome]
        if missing:
            raise ValueError(f"Chromosome(s) specified in --chroms not found in '{args.fastaFile}': {', '.join(missing)}")
        selectedChroms = [c for c in args.chroms if len(genome[c]) >= args.minChromLen]
    else:
        selectedChroms = [c for c, seq in genome.items() if len(seq) >= args.minChromLen]

    if not selectedChroms:
        raise ValueError(f"No chromosomes in '{args.fastaFile}' passed --chroms / --minChromLen ({args.minChromLen})")
    print(f"# Scanning {len(selectedChroms)} chromosome(s) (>= {args.minChromLen} bp)")

    # Stage 1: streaming VCF+FASTA scan across each chromosome
    shortlistByChrom = {}
    allShortlisted = []
    candCounter = 0
    totalDiag = 0

    for chrom in selectedChroms:
        vcfContig = resolve_vcf_contig(vcf.contigs, chrom, prefix=args.vcfPrefix)
        if vcfContig is None:
            print(f"# [warn] chromosome '{chrom}' not found in VCF; skipping")
            shortlistByChrom[chrom] = []
            continue
        sl, nDiag, nBins, candCounter = _scan_chrom_autodesign(
            vcf, vcfContig, chrom, genome[chrom], g1Indices, g2Indices,
            len(vcf.samples), args, candCounter,
        )
        shortlistByChrom[chrom] = sl
        allShortlisted.extend(sl)
        totalDiag += nDiag
        print(f"#   {chrom} ({len(genome[chrom]):,} bp): {nDiag:,} diagnostic variants -> {nBins:,} clean 1kb bins -> {len(sl)} shortlisted")

    print(f"# Stage 1 total: {totalDiag:,} diagnostic variant(s) -> {len(allShortlisted)} shortlisted across {len(selectedChroms)} chromosome(s)")

    # Stage 2: single batched BAM pileup per BAM across all shortlisted windows
    bamPileups = {}
    if bamInfo and allShortlisted:
        for si, binfo in bamInfo.items():
            contigWins = {}
            for c in allShortlisted:
                if si in c["stage1_fails"]:
                    continue
                bContig = resolve_vcf_contig(binfo["contigs"], c["chrom"], prefix=args.vcfPrefix)
                if bContig is None:
                    continue
                c["bam_contigs"][si] = bContig
                wStart = max(1, c["left_ref_end"] - args.maxFlank + 1)
                wEnd = min(len(genome[c["chrom"]]), c["right_ref_start"] + args.maxFlank - 1)
                contigWins.setdefault(bContig, []).append((c["cand_id"], wStart, wEnd))
            samplePileups = samtools.pileup_windows(binfo["bam"], contigWins)
            for cid, wp in samplePileups.items():
                bamPileups[(si, cid)] = wp

    stage2ByChrom = {}
    totalStage2 = 0
    for chrom in selectedChroms:
        chromSeq = genome[chrom]
        chromLen = len(chromSeq)
        passed = []
        for c in shortlistByChrom.get(chrom, []):
            built = _build_and_verify_candidate(
                c, chromSeq, c["local_records"], c["local_starts"], c["local_max_ends"],
                g1Indices, g2Indices, vcf.samples, bamInfo, bamPileups, args,
            )
            if built is not None:
                # Release local VCF records once verified
                built.pop("local_records", None)
                built.pop("local_starts", None)
                built.pop("local_max_ends", None)
                passed.append(built)
        passed.sort(key=lambda x: _autodesign_rank_key(x, chromLen))
        stage2ByChrom[chrom] = passed
        totalStage2 += len(passed)

    print(f"# Stage 2 (flanks/BAM/haplotypes): {totalStage2} candidate(s) passed filters")

    # Stage 3: batched multi-genome minimap2 uniqueness verification across all chromosomes
    verifiedByChrom = {chrom: [] for chrom in selectedChroms}
    cursorByChrom = {chrom: 0 for chrom in selectedChroms}
    batchSize = max(args.numMarkers * 10, 25)

    while True:
        toVerify = []
        for chrom in selectedChroms:
            chromLen = len(genome[chrom])
            curVerified = sorted(verifiedByChrom[chrom], key=lambda x: _autodesign_rank_key(x, chromLen))
            spaced = _select_spaced(curVerified, args.numMarkers, args.minSpacing)
            # Stop expanding this chromosome once we have enough spaced markers with perfect uniqueness
            if (len(spaced) >= args.numMarkers and
                    all(m["extra_missing"] == 0 and m["min_genome_mapq"] >= 60 for m in spaced)):
                continue
            pool = stage2ByChrom[chrom]
            start = cursorByChrom[chrom]
            if start >= len(pool):
                continue
            end = min(len(pool), start + batchSize)
            toVerify.extend(pool[start:end])
            cursorByChrom[chrom] = end
        if not toVerify:
            break
        uniquePassed = _verify_uniqueness_batch(
            toVerify, args.fastaFile, args.extraGenomes,
            args.minMAPQ, args.minimap2, args.threads,
        )
        for c in uniquePassed:
            verifiedByChrom[c["chrom"]].append(c)

    # Stage 4: select top markers per chromosome and rank chromosomes from best to worst
    chromResults = []
    emptyChroms = []
    for chrom in selectedChroms:
        chromLen = len(genome[chrom])
        verified = sorted(verifiedByChrom[chrom], key=lambda x: _autodesign_rank_key(x, chromLen))
        chosen = _select_spaced(verified, args.numMarkers, args.minSpacing)
        if chosen:
            bestKey = _autodesign_rank_key(chosen[0], chromLen)
            chromResults.append((bestKey, chrom, chosen))
        else:
            emptyChroms.append(chrom)
            print(f"# [warn] chromosome '{chrom}': no suitable unique markers found")

    chromResults.sort(key=lambda x: (x[0], x[1]))

    cols = [
        "kasp_sequence", "chrom", "pos", "chrom_rank", "rank", "type",
        "group1_allele", "group2_allele",
        "group1_suitable", "group1_ratio", "group2_suitable", "group2_ratio",
        "overall_suitable", "overall_ratio", "diagnostic_groups", "failed_samples",
        "left_len", "right_len", "flank_snps", "core_snps", "disc_sides",
        "gc_left", "gc_right", "max_homopolymer", "max_dinuc_repeat",
        "bam_min_depth", "bam_mean_depth", "bam_depth_ratio",
        "bam_mean_mapq", "bam_max_clip_frac", "bam_max_uncalled_frac",
        "ref_mapq", "ref_hits", "min_genome_mapq", "extra_genomes_check",
    ]

    totalWritten = 0
    with open(args.outputFileName, "w") as fileOut:
        fileOut.write("\t".join(cols) + "\n")
        for chromRank, (_, chrom, chosen) in enumerate(chromResults, 1):
            for rank, c in enumerate(chosen, 1):
                row = [
                    c["kasp_sequence"], c["chrom"], c["pos"], chromRank, rank, c["type"],
                    c["group1_allele"], c["group2_allele"],
                    c["group1_suitable"], f"{c['group1_ratio']:.3f}",
                    c["group2_suitable"], f"{c['group2_ratio']:.3f}",
                    c["overall_suitable"], f"{c['overall_ratio']:.3f}",
                    c["diagnostic_groups"], c["failed_samples"],
                    c["left_len"], c["right_len"], c["flank_snps"], c["core_snps"], c["disc_sides"],
                    f"{c['gc_left']:.1f}", f"{c['gc_right']:.1f}",
                    c["max_homopolymer"], c["max_dinuc_repeat"],
                    c["bam_min_depth"], c["bam_mean_depth"], c["bam_depth_ratio"],
                    c["bam_mean_mapq"], c["bam_max_clip_frac"], c["bam_max_uncalled_frac"],
                    c["ref_mapq"], c["ref_hits"], c["min_genome_mapq"], c["extra_genomes_check"],
                ]
                fileOut.write("\t".join(str(x) for x in row) + "\n")
                totalWritten += 1

    print(f"# Designed {totalWritten} marker(s) across {len(chromResults)}/{len(selectedChroms)} chromosome(s) (ranked best to worst)")
