# Tests

```bash
Rscript tests/test_syntax.R
Rscript tests/test_input_contract.R
Rscript tests/test_demo_end_to_end.R
```

The first two tests do not require `terra` or `REddyProc`. The full demo test reports `SKIPPED` when heavy dependencies are unavailable; it never presents a skipped demo as a scientifically validated result.
