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

import os, re, shutil, subprocess, tempfile

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
LEAD_HCLIP_RE = re.compile(r"^(\d+)H")


def parse_cigar(cigar):
    '''
    Parses a SAM CIGAR string into a list of (length, operation) tuples.

    Parameters:
        cigar -- a SAM CIGAR string (e.g. "50M2I30M")
    Returns:
        ops -- a list of (int, str) tuples
    '''
    return [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]


def query_to_ref_pos(pos1, cigar, queryIdx):
    '''
    Maps a 0-based query index (in SAM SEQ orientation, after leading hard
    clips) to its 1-based reference position, or None if that base is clipped
    or inserted.

    Parameters:
        pos1 -- 1-based leftmost mapping position on the reference (SAM POS)
        cigar -- SAM CIGAR string
        queryIdx -- 0-based index into SAM SEQ (after any leading hard clips)
    Returns:
        refPos -- 1-based reference position as int, or None
    '''
    q, r = 0, pos1
    for n, op in parse_cigar(cigar):
        if op in "M=X":
            if q <= queryIdx < q + n:
                return r + (queryIdx - q)
            q += n
            r += n
        elif op in "IS":
            if q <= queryIdx < q + n:
                return None
            q += n
        elif op in "DN":
            r += n
    return None


def alignment_length(cigar):
    '''
    Returns the aligned query length (sum of M, =, X, and I CIGAR operations).

    Parameters:
        cigar -- SAM CIGAR string
    Returns:
        alnLen -- integer aligned query length
    '''
    return sum(n for n, op in parse_cigar(cigar) if op in "M=XI")


def leading_hard_clip(cigar):
    '''
    Returns the length of a leading hard clip ('H') in a CIGAR string, or 0.

    Parameters:
        cigar -- SAM CIGAR string
    Returns:
        leadClip -- integer number of leading hard-clipped bases
    '''
    m = LEAD_HCLIP_RE.match(cigar)
    return int(m.group(1)) if m else 0


def parse_sam(samText):
    '''
    Parses mapped alignments from SAM text (skipping headers and unmapped
    records with FLAG & 4).

    Parameters:
        samText -- string containing SAM output
    Returns:
        records -- list of dicts with keys: qname, flag, chrom, pos, mapq,
                   cigar, strand, primary, aln_len, lead_hclip
    '''
    records = []
    for line in samText.splitlines():
        if not line or line.startswith("@"):
            continue
        fields = line.split("\t")
        qname = fields[0]
        flag = int(fields[1])
        if flag & 4:
            continue
        cigar = fields[5]
        records.append({
            "qname": qname,
            "flag": flag,
            "chrom": fields[2],
            "pos": int(fields[3]),
            "mapq": int(fields[4]),
            "cigar": cigar,
            "strand": "-" if (flag & 16) else "+",
            "primary": not (flag & 0x900),
            "aln_len": alignment_length(cigar),
            "lead_hclip": leading_hard_clip(cigar),
        })
    return records


class Minimap2:
    '''
    Wrapper for running minimap2 alignments against a reference FASTA and
    parsing the resulting SAM alignments.
    '''
    def __init__(self, targetFasta, exe=None, threads=1):
        self.targetFasta = targetFasta
        self.exe = exe
        self.threads = threads

    @property
    def targetFasta(self):
        return self._targetFasta

    @targetFasta.setter
    def targetFasta(self, value):
        if not isinstance(value, str):
            raise TypeError("targetFasta must be a string")
        if not os.path.isfile(value):
            raise FileNotFoundError(f"Target FASTA file '{value}' does not exist")
        self._targetFasta = os.path.abspath(value)

    @property
    def exe(self):
        return self._exe

    @exe.setter
    def exe(self, value):
        if value is None:
            self._exe = shutil.which("minimap2")
        else:
            if not isinstance(value, str):
                raise TypeError("exe must be a string or None")
            self._exe = os.path.abspath(value)

    @property
    def threads(self):
        return self._threads

    @threads.setter
    def threads(self, value):
        if not isinstance(value, int) or value < 1:
            raise ValueError("threads must be a positive integer")
        self._threads = value

    def _require_exe(self):
        if self._exe is None or not os.path.isfile(self._exe):
            errorMsg = (f"minimap2 executable not found at '{self._exe}'" if self._exe is not None
                        else "minimap2 executable not locateable through system PATH variable")
            raise FileNotFoundError(errorMsg)

    def align_fasta(self, queryFasta, preset="sr", secondary=True, maxSecondary=10, extraArgs=()):
        '''
        Runs minimap2 in SAM output mode (-a) aligning queryFasta against
        self.targetFasta.

        Parameters:
            queryFasta -- path to query FASTA file
            preset -- minimap2 -x preset (default: "sr")
            secondary -- whether to output secondary alignments (default: True)
            maxSecondary -- maximum number of secondary alignments (-N; default: 10)
            extraArgs -- iterable of additional minimap2 CLI arguments
        Returns:
            samText -- SAM alignment output as a string
        '''
        self._require_exe()
        cmd = [
            self._exe, "-a", "-x", preset,
            *extraArgs,
            f"--secondary={'yes' if secondary else 'no'}",
            "-N", str(maxSecondary),
            "-t", str(self._threads),
            self._targetFasta, queryFasta,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"minimap2 failed (exit code {proc.returncode}):\n{proc.stderr}")
        return proc.stdout

    def align_sequences(self, sequences, preset="sr", secondary=True, maxSecondary=10, extraArgs=()):
        '''
        Writes (name, sequence) pairs to a temporary FASTA, aligns them with
        minimap2, and returns parsed mapped SAM records.

        Parameters:
            sequences -- iterable of (name, sequence) pairs
            preset -- minimap2 -x preset (default: "sr")
            secondary -- whether to output secondary alignments (default: True)
            maxSecondary -- maximum number of secondary alignments (-N; default: 10)
            extraArgs -- iterable of additional minimap2 CLI arguments
        Returns:
            records -- list of parsed mapped SAM record dicts (see parse_sam)
        '''
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
            for name, seq in sequences:
                tf.write(f">{name}\n{seq}\n")
            queryPath = tf.name
        try:
            sam = self.align_fasta(queryPath, preset=preset, secondary=secondary,
                                   maxSecondary=maxSecondary, extraArgs=extraArgs)
        finally:
            if os.path.exists(queryPath):
                os.unlink(queryPath)
        return parse_sam(sam)
