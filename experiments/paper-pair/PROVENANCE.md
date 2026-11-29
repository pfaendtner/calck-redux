# Paper-pair experiment — provenance

Rules, as understood from [PROMPT.md](PROMPT.md):

1. Two papers, one chosen by Jim Pfaendtner and one by Claude, each reporting
   gas-phase thermochemistry of small molecules, published before 2010, with
   basis sets small enough for a laptop. Both are to be reproduced.
2. Codes or data sets linked from inside either paper may not be used.
3. Claude's choice stays undisclosed until it has good results.
4. Claude may not change its paper without a clear justification recorded here.
5. The constraints of the parent project still hold: laptop only, no HPC.

## Claude's pick: sealed commitment

Rules 3 and 4 pull against each other: the choice has to be fixed now but not
shown. So the choice is committed by hash. Claude wrote its pick (full
citation, DOI, reasons, known limitations, and a random salt) to a text file
that is kept out of the repository (`.sealed/claude_pick.txt`, git-ignored)
and records here the SHA-256 of that file:

    ada5cc8ec74c7fa702b3a180ca8c61cf2d254c3b9146c6f8ef652961f9d3a489

At reveal, the file is committed unchanged; `shasum -a 256` on it must give
the value above. Committed 2026-11-29, before any calculation for this
experiment and before Jim's paper was received.

## Jim's pick

Not yet received.

## Change log

| Date | Event |
|---|---|
| 2026-11-29 | Prompt recorded verbatim; Claude's pick sealed (hash above). No calculations yet. |
