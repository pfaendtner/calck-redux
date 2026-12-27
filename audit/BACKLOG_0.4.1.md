# Backlog for hr1d 0.4.1

Deferred from the tenth round of the independent review (27 December
2026) by agreement of the first author and the reviewer: version 0.4.0 is
stabilised on the three Class A findings of that round, and what follows
is not part of its acceptance. Nothing here is implemented. No item is
known to give a wrong scientific result without a message in a supported
workflow; where an item can mislead, the "current limitation" says how.

Source of each item: the reviewer's report
(`independent_audit/round10_reply.md` in its audit directory, classes B
and D), or this work's response (`audit/response_round10.md`), as marked.
"Supported workflow" means: one Gaussian calculation per file as `hr1d`
prepares it (a single job, or the Opt+Freq pair), or Psi4 records written
by `hr1d`.

| # | Item | Rationale | Current limitation | Suggested acceptance test |
|---|---|---|---|---|
| 1 | Geometry-fit boundary (reviewer, B) | The limit for "two tables are one structure" is 5 × 10⁻⁵ Å, compared in floating point | A misfit of exactly 50 microångströms under a translation was refused; 49.5 passed and 50.5 failed. Whether the limit is inclusive is not defined | State the convention (inclusive or exclusive) and test 49.5, 50.0 and 50.5 microångströms with and without a translation |
| 2 | Route indentation (reviewer, B) | A route section is recognised by a line that starts with one blank and `#` | A second route line with two or more leading blanks is not seen as a second route section; two opening route lines before one closing line are read as one route | Second route sections at 1, 2 and 26 leading blanks in a frequency job and a scan job: all refused |
| 3 | The pair is not checked to be Opt then Freq of one run (reviewer, B) | The contract says "the two jobs of one Opt Freq input" | The code asks only for a first job that ended normally without frequencies and a second with `Geom=AllCheck`. A single point followed by an AllCheck frequency job is verified; an explicit new Gaussian run with another checkpoint file before the continuation is verified. No number changed in the reviewer's controls | SP + AllCheck Freq refused; a new run ("Entering Gaussian System") in front of the continuation refused; the three retained pairs read |
| 4 | Level equivalence not proved (reviewer, B) | The frequency job takes the name of its level from the optimisation when both print the same basis | When the basis names differ and no basis line is printed, the reader returns an unresolved level; the library stops, but `hr1d g16` still writes a species | `hr1d g16` refuses, or marks the species, when the level of the pair is unresolved; documents distinguish "not proved equal" from "proved different" |
| 5 | Extra displacement row that starts with an integer (reviewer, B) | The end of a block of normal modes is found by the first token of the next line | An extra last row whose first displacement is an unsigned integer (for instance a repeated row `2 8 0 ...`) is taken for the next header and passed over. The vectors returned were unchanged in the reviewer's controls | Such a row after the last atom of the first and of the last block, ordinary and high-precision layout: refused |
| 6 | High-precision and ordinary vectors are not compared (reviewer, B) | A `Freq=HPModes` log prints the modes twice | The frequencies of the two layouts are compared; the vectors are not, and the high-precision ones are used | A file whose two layouts give different vectors (beyond rounding to the printed digits): refused |
| 7 | Run-time check of the coordinate frame (reviewer, D; this work) | The normal modes are in the standard orientation when a job prints one | The reader relies on the order of the tables. A last evaluation with an input orientation only, in a job that prints standard orientations elsewhere, is read in the input frame (kept from round 9: the 1.22 Å then 1.14 Å case). A standard orientation followed by an input orientation within 5 × 10⁻⁵ Å is read as one evaluation, so a structure that moved by less than that returns the earlier table | Mass-weighted projection of the modes on rigid motions below a stated threshold for the three retained logs and above it for a rotated geometry; the threshold justified from those numbers |
| 8 | Consent before any species is started (reviewer, B) | `hr1d rxn` examines all species before it prepares anything | Whether a species needs `--accept-unverified` or `--allow-missing` is known only at build time; the command can stop there after preparing or starting another species. Consent itself is not bypassed | A reaction with one species that needs consent and one that needs a calculation: nothing is prepared and no backend is called before the consent refusal |
| 9 | Other Gaussian versions and layouts (reviewer, B) | All seven retained logs are Gaussian 16 A.03, B3LYP, ordinary mode layout | No real `Freq=HPModes` log, MP2 log or log of another version has been read. Made-up files do not establish compatibility | One real log of each kind read and compared with Gaussian's own thermochemistry, as in `results/tables/gaussian_check.md` |
| 10 | Title section with a line of dashes (this work) | The title is found as the text between the first two lines of dashes after the route section | A title that itself holds a line made only of dashes ends the title early; a statement-shaped line after it would be read as the job's statement | A two-part title with a dashed line and a statement-shaped line after it: no state read |
| 11 | A fragment that prints only what a frequency job prints (reviewer and this work) | A geometry, an energy or a contradicting statement after the frequency section is refused | A termination line, or a symmetry-number line, appended to a frequency job that lost its own cannot be told from the job's own output | None proposed: the reviewer classes this as a limitation. To be stated in the documents; a check of Gaussian's closing lines (job cpu time, archive entry) could narrow it |
| 12 | A job that prints calculation output after its frequencies (this work) | New in 0.4.0: such a file is refused | If a supported Gaussian job type prints a geometry or an energy after the frequency section (none of the retained logs does), its log is refused although it is one calculation | Collect real logs of the job types in question; read, or refuse with a message that names the job type |
| 13 | A title that starts with `#` (reviewer accepts for 0.4.0) | It cannot be told from a second route section | Refused, with a message that says to remove the `#` | Title read by position after the route section; `#` titles read |
| 14 | Wording in the documents (reviewer, B) | README, MANUSCRIPT and PROVENANCE describe the reader | Corrected in 0.4.0 where materially misleading; a full pass for "always/never" wording about refusals and row completeness is outstanding | A reading of the five documents against the code by the reviewer with no B wording item left |
| 15 | Usability of refusals | Refusal messages are long and written for the review | No user has yet tried the Gaussian route from a clone | Notes from the first author's user trial turned into issues |

Not in this backlog, by decision: general selection among several jobs
of one file, mixed levels in one file, expanded stereochemical matching
(the reviewer's class D, outside the release decision); and the
scientific scope the software does not check (conformer, convergence,
method, rotor choice, symmetry numbers, stereochemistry, isotopes, bond
orders and spin state against the SMILES), which stays a documented
limit (class C).
