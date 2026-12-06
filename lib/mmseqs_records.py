"""Portable readers for MMseqs numeric databases and FASTA records."""
import bisect
import contextlib
import mmap


class MMseqsData:
    """Read logical offsets from either one data file or numbered MMseqs shards."""
    def __init__(self, prefix):
        self.stack = contextlib.ExitStack()
        self.maps = []
        self.starts = []
        self.total = 0
        files = [prefix] if prefix.is_file() else sorted(
            (f for f in prefix.parent.glob(prefix.name + '.*')
             if f.name[len(prefix.name) + 1:].isdigit()),
            key=lambda f: int(f.name[len(prefix.name) + 1:]))
        if not files:
            raise FileNotFoundError('No MMseqs data files for ' + str(prefix))
        try:
            for path in files:
                handle = self.stack.enter_context(path.open('rb'))
                size = path.stat().st_size
                if not size:
                    continue
                self.starts.append(self.total)
                self.maps.append(self.stack.enter_context(mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ)))
                self.total += size
        except BaseException:
            self.stack.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.stack.close()

    def __getitem__(self, region):
        start, stop = region.start, region.stop
        if region.step not in (None, 1) or not (0 <= start <= stop <= self.total):
            raise ValueError('Invalid MMseqs data interval')
        chunks = []
        while start < stop:
            i = bisect.bisect_right(self.starts, start) - 1
            local = start - self.starts[i]
            size = min(stop - start, len(self.maps[i]) - local)
            chunks.append(self.maps[i][local:local + size])
            start += size
        return b''.join(chunks)


def fasta_records(path):
    header = None
    seq = []
    with path.open('rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if header is not None:
                    yield header, b''.join(seq)
                header = line[1:].strip()
                seq = []
            else:
                seq.append(line.strip())
    if header is not None:
        yield header, b''.join(seq)
