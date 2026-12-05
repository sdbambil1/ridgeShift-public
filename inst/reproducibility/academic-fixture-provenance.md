# Academic plotting fixtures

These fixtures are deterministic synthetic statistical summaries.
They replace a historical binary fixture whose original construction
and redistribution rights could not be established.

No external dataset, empirical research result, individual record,
confidential information, or random sample is used.
Values are selected solely to exercise graphical regression cases.

The generator constructs candidate scores, policy selections,
allocation decisions, oracle risks, selection regrets, paired
risk contrasts and illustrative interval endpoints.

The intervals are graphical test inputs, not computed inferential
results. They intentionally include signed contrasts, an interval
excluding its point estimate, and a zero-width interval.

The generator does not consume or alter the caller's RNG state.

Regenerate from the package source directory:

```sh
Rscript inst/reproducibility/generate-academic-fixtures.R tests/academic-plot-fixtures.rds
```

Distribution: MIT, consistent with the package LICENSE.
The replacement and its distribution are authorized by the maintainer.

The original fixture remains preserved in the historical release.
These summaries are not scientific findings.
