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

import bisect, os, shutil, statistics, subprocess, sys, tempfile

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from minimap2 import parse_cigar

# Exclude unmapped (4), secondary (256), QC-fail (512), duplicate (1024),
# and supplementary (2048) alignments.
PRIMARY_FILTER_FLAG = 3844
MIN_BASE_QUAL = 13
MIN_SOFT_CLIP = 5


def has_bam_index(bamFile):
    '''
    Returns True if a BAM/CRAM index file (.bai, .csi, or .crai) exists
    alongside bamFile.
    '''
    candidates = [bamFile + ".bai", bamFile + ".csi", bamFile + ".crai"]
    if bamFile.endswith(".bam"):
        candidates.append(bamFile[:-4] + ".bai")
    elif bamFile.endswith(".cram"):
        candidates.append(bamFile[:-5] + ".crai")
    return any(os.path.isfile(p) for p in candidates)


def _merge_intervals(intervals):
    '''
    Merges overlapping or adjacent 1-based closed intervals (start1, end1).
    '''
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= merged[-1][1] + 1:
            if end > merged[-1][1]:
                merged[-1][1] = end
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


class WindowPileup:
    '''
    Per-base read pileup and alignment quality statistics accumulated across a
    1-based closed genomic window [start, end].
    '''
    __slots__ = ("start", "end", "length", "depth", "delDepth", "insDepth",
                 "baseCounts", "nReads", "mapqSum", "mq0Reads", "clippedReads")

    def __init__(self, start, end):
        self.start = start
        self.end = end
        self.length = end - start + 1
        self.depth = [0] * self.length
        self.delDepth = [0] * self.length
        self.insDepth = [0] * self.length
        self.baseCounts = [{"A": 0, "C": 0, "G": 0, "T": 0} for _ in range(self.length)]
        self.nReads = 0
        self.mapqSum = 0
        self.mq0Reads = 0
        self.clippedReads = 0

    def add_read(self, pos1, mapq, cigarOps, seq, qual):
        '''
        Updates window statistics with one mapped primary read.
        '''
        self.nReads += 1
        self.mapqSum += mapq
        if mapq == 0:
            self.mq0Reads += 1

        hasQual = (qual != "*" and len(qual) == len(seq))
        r = pos1
        q = 0
        clippedInWindow = False

        for n, op in cigarOps:
            if op in "M=X":
                # Overlap between [r, r + n - 1] and [self.start, self.end]
                ovStart = r if r > self.start else self.start
                ovEnd = r + n - 1
                if ovEnd > self.end:
                    ovEnd = self.end
                if ovStart <= ovEnd:
                    qOffset = q + (ovStart - r)
                    wOffset = ovStart - self.start
                    span = ovEnd - ovStart + 1
                    for i in range(span):
                        idx = wOffset + i
                        self.depth[idx] += 1
                        if not hasQual or (ord(qual[qOffset + i]) - 33) >= MIN_BASE_QUAL:
                            base = seq[qOffset + i].upper()
                            if base in ("A", "C", "G", "T"):
                                self.baseCounts[idx][base] += 1
                r += n
                q += n
            elif op == "I":
                # Anchor insertion at the immediately preceding reference base
                anchor = r - 1
                if self.start <= anchor <= self.end:
                    self.insDepth[anchor - self.start] += 1
                q += n
            elif op == "D":
                ovStart = r if r > self.start else self.start
                ovEnd = r + n - 1
                if ovEnd > self.end:
                    ovEnd = self.end
                if ovStart <= ovEnd:
                    wOffset = ovStart - self.start
                    for i in range(ovEnd - ovStart + 1):
                        self.delDepth[wOffset + i] += 1
                r += n
            elif op == "N":
                r += n
            elif op == "S":
                if n >= MIN_SOFT_CLIP and self.start <= r <= self.end:
                    clippedInWindow = True
                q += n
            elif op == "H":
                pass

        if clippedInWindow:
            self.clippedReads += 1

    @property
    def mean_mapq(self):
        return (self.mapqSum / self.nReads) if self.nReads > 0 else 0.0

    @property
    def mq0_frac(self):
        return (self.mq0Reads / self.nReads) if self.nReads > 0 else 1.0

    @property
    def clip_frac(self):
        return (self.clippedReads / self.nReads) if self.nReads > 0 else 0.0

    def subwindow_depth_stats(self, subStart, subEnd):
        '''
        Returns (minDepth, meanDepth, maxDepth) across 1-based closed
        [subStart, subEnd] inside this window.
        '''
        lo = max(0, subStart - self.start)
        hi = min(self.length, subEnd - self.start + 1)
        if lo >= hi:
            return 0, 0.0, 0
        vals = self.depth[lo:hi]
        return min(vals), sum(vals) / len(vals), max(vals)

    def position_uncalled_frac(self, pos1, allowedBases):
        '''
        Returns the fraction of reads at 1-based pos1 supporting a base outside
        allowedBases, or a deletion/insertion at pos1.
        '''
        idx = pos1 - self.start
        if idx < 0 or idx >= self.length:
            return 0.0
        counts = self.baseCounts[idx]
        totalBases = counts["A"] + counts["C"] + counts["G"] + counts["T"]
        dels = self.delDepth[idx]
        denom = totalBases + dels
        if denom == 0:
            return 0.0
        badBases = sum(c for b, c in counts.items() if b not in allowedBases)
        badIndels = max(dels, self.insDepth[idx])
        return min(1.0, (badBases + badIndels) / denom)


class Samtools:
    '''
    Wrapper for inspecting indexed BAM/CRAM alignments via the samtools CLI.
    '''
    def __init__(self, exe=None, threads=1):
        self.exe = exe
        self.threads = threads

    @property
    def exe(self):
        return self._exe

    @exe.setter
    def exe(self, value):
        if value is None:
            self._exe = shutil.which("samtools")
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
            errorMsg = (f"samtools executable not found at '{self._exe}'" if self._exe is not None
                        else "samtools executable not locateable through system PATH variable")
            raise FileNotFoundError(errorMsg)

    def _run(self, args):
        self._require_exe()
        proc = subprocess.run([self._exe, *args], capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"samtools {' '.join(args[:2])} failed (exit code {proc.returncode}):\n{proc.stderr}")
        return proc.stdout

    def get_header_info(self, bamFile):
        '''
        Parses @SQ contigs/lengths and @RG sample names (SM tags) from a BAM
        header.

        Parameters:
            bamFile -- path to BAM/CRAM file
        Returns:
            info -- dict with keys 'contigs' (dict of name -> length) and
                    'samples' (ordered list of unique @RG SM values)
        '''
        header = self._run(["view", "-H", bamFile])
        contigs = {}
        samples = []
        seenSamples = set()
        for line in header.splitlines():
            if line.startswith("@SQ\t"):
                sn, ln = None, None
                for field in line.split("\t")[1:]:
                    if field.startswith("SN:"):
                        sn = field[3:]
                    elif field.startswith("LN:"):
                        ln = int(field[3:])
                if sn is not None and ln is not None:
                    contigs[sn] = ln
            elif line.startswith("@RG\t"):
                for field in line.split("\t")[1:]:
                    if field.startswith("SM:"):
                        sm = field[3:]
                        if sm not in seenSamples:
                            samples.append(sm)
                            seenSamples.add(sm)
        return {"contigs": contigs, "samples": samples}

    def estimate_contig_depths(self, bamFile, sampleReads=1000):
        '''
        Quickly estimates mean read depth per contig using 'samtools idxstats'
        and the mean read length of the first sampleReads primary mapped reads.

        Parameters:
            bamFile -- path to indexed BAM file
            sampleReads -- number of primary mapped reads used to estimate read length
        Returns:
            depths -- dict mapping contig name -> estimated mean depth (float)
        '''
        self._require_exe()
        idxText = self._run(["idxstats", bamFile])

        # Sample read lengths from the start of the BAM
        proc = subprocess.Popen(
            [self._exe, "view", "-F", str(PRIMARY_FILTER_FLAG), bamFile],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        readLens = []
        try:
            for line in proc.stdout:
                seq = line.split("\t", 10)[9]
                if seq != "*":
                    readLens.append(len(seq))
                    if len(readLens) >= sampleReads:
                        break
        finally:
            proc.stdout.close()
            proc.terminate()
            proc.wait()

        meanLen = statistics.mean(readLens) if readLens else 150.0
        depths = {}
        for line in idxText.splitlines():
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            contig, length, mapped = parts[0], int(parts[1]), int(parts[2])
            if contig != "*" and length > 0:
                depths[contig] = (mapped * meanLen) / length
        return depths

    def pileup_windows(self, bamFile, contigWindows):
        '''
        Computes per-base depth, base counts, deletion/insertion counts, MAPQ,
        and soft-clipping metrics across multiple 1-based closed genomic windows
        in a single batched 'samtools view -L' pass.

        Parameters:
            bamFile -- path to indexed BAM file
            contigWindows -- dict mapping BAM contig name -> list of
                             (windowId, start1, end1) tuples
        Returns:
            pileups -- dict mapping windowId -> WindowPileup
        '''
        self._require_exe()
        pileups = {}
        byContig = {}
        bedLines = []

        for contig, winList in contigWindows.items():
            if not winList:
                continue
            sortedWins = sorted(winList, key=lambda x: (x[1], x[2]))
            byContig[contig] = {
                "starts": [w[1] for w in sortedWins],
                "windows": [],
                "maxEnd": [],
            }
            runningMax = 0
            for winId, start1, end1 in sortedWins:
                start1 = max(1, start1)
                wp = WindowPileup(start1, end1)
                pileups[winId] = wp
                byContig[contig]["windows"].append(wp)
                if end1 > runningMax:
                    runningMax = end1
                byContig[contig]["maxEnd"].append(runningMax)
            for s1, e1 in _merge_intervals([(max(1, w[1]), w[2]) for w in sortedWins]):
                bedLines.append(f"{contig}\t{s1 - 1}\t{e1}\n")

        if not bedLines:
            return pileups

        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
            tf.writelines(bedLines)
            bedPath = tf.name

        try:
            cmd = [self._exe, "view", "-F", str(PRIMARY_FILTER_FLAG), "-L", bedPath]
            if self._threads > 1:
                cmd += ["-@", str(self._threads - 1)]
            cmd.append(bamFile)

            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            for line in proc.stdout:
                fields = line.split("\t", 11)
                contig = fields[2]
                entry = byContig.get(contig)
                if entry is None:
                    continue
                pos1 = int(fields[3])
                mapq = int(fields[4])
                cigar = fields[5]
                seq = fields[9]
                qual = fields[10]
                cigarOps = parse_cigar(cigar)
                refSpan = sum(n for n, op in cigarOps if op in "M=XDN")
                readEnd = pos1 + max(refSpan, 1) - 1

                # Find all windows with window.start <= readEnd and window.end >= pos1
                starts = entry["starts"]
                windows = entry["windows"]
                maxEnds = entry["maxEnd"]
                hi = bisect.bisect_right(starts, readEnd)
                idx = hi - 1
                while idx >= 0 and maxEnds[idx] >= pos1:
                    wp = windows[idx]
                    if wp.end >= pos1 and wp.start <= readEnd:
                        wp.add_read(pos1, mapq, cigarOps, seq, qual)
                    idx -= 1

            stderrText = proc.stderr.read()
            ret = proc.wait()
            if ret != 0:
                raise RuntimeError(f"samtools view failed (exit code {ret}):\n{stderrText}")
        finally:
            if os.path.exists(bedPath):
                os.unlink(bedPath)

        return pileups
