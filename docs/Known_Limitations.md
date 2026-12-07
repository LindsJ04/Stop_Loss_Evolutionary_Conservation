# Known limitations — historical implementation

- The original phastCons averages must be checked for values outside [0,1]. A prior review flagged a value of 1.047; original chromosome tracks are needed to verify the calculation.
- Review BED coordinate conventions, exon traversal and reverse-strand windows; off-by-one counting and a fixed denominator can bias scores.
- Check missing score handling rather than treating missing values as zero.
- Check overlap between stop-loss and randomized comparison transcript sets, and duplicate entries arising from multiple variants per transcript. Membership checks against a pandas Series may test its index rather than its values.
- Check exact transcript identifier matching, random seeds and reverse-complement alignment handling.
- No conclusions about differential conservation should be treated as validated until these issues are resolved. This package preserves the original work for transparency; no fixes were applied.
