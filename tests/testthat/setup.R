## Partial matching of names is a silent source of mistakes (Advanced R,
## 2nd edition, section 4.3.4): `$` on a list and `attr()` match an
## abbreviated name without saying so. Every test runs with the warnings
## for these two on. The one for function arguments stays off, because a
## dependency trips it (`seq(along = )` in the cluster package); the
## package's own code was checked with all three on 2026-12-06 and raised
## none.
options(warnPartialMatchDollar = TRUE, warnPartialMatchAttr = TRUE)
