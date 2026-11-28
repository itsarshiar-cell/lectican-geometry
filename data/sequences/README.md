# data/sequences/ -- provenance and terms

Sequence data in this directory is derived from **UniProt**, which
distributes under **CC-BY 4.0**. It is *not* covered by this repository's
MIT license (see the root `LICENSE` and the License section of the root
README). If you reuse these files, credit UniProt and the accession.

Cite as: The UniProt Consortium, https://www.uniprot.org/

## What is actually stored here

| File | Accession | Length | Status |
| --- | --- | --- | --- |
| `Q96GW7_brevican_human.fasta` | Q96GW7 (SV=2) | 911 aa | **diffed against UniProt 2026-11-25 -- identical** |
| `P55068_brevican_rat.fasta` | P55068 (SV=2) | 883 aa | added 2026-11-28 for the out-of-sample rule test |

Rat was originally cited but not stored, on the grounds that METHODS.md 6
is residue arithmetic rather than sequence processing. That changed when
`tests/test_rule_generalisation.py` began scanning the rat sequence
directly -- a test cannot depend on a file that is not in the repo. It
also closes the gap noted earlier: the identical `EDGGGGSSTPEDP` context
across species is now re-derivable from committed data.

One accession is still cited but not stored:

| Accession | Species | Length | Why it is not here |
| --- | --- | --- | --- |
| Q28062 | Bovine | 912 aa | Used only to confirm Yamada's bovine sites map to human 418/575/587 -- no code reads it |

Note that **Q63351**, cited as rat brevican in earlier drafts of
METHODS.md, does not exist -- the REST endpoint returns an empty record.
Rat brevican is P55068.

## Re-pulling and verifying

The human file should always match UniProt exactly. To check:

```sh
curl -s https://rest.uniprot.org/uniprotkb/Q96GW7.fasta -o /tmp/check.fasta
diff <(grep -v '^>' data/sequences/Q96GW7_brevican_human.fasta | tr -d '\n') \
     <(grep -v '^>' /tmp/check.fasta | tr -d '\n') && echo IDENTICAL
```

`tests/test_verified_facts.py` asserts the length, the Glu400-Ser401
bond and the Ser418 context on every run, so local corruption is caught
offline. It does **not** re-fetch from UniProt -- the suite is
deliberately network-free and deterministic. The diff above is the thing
that catches UniProt itself revising the entry, and is worth running
before any submission.

To reproduce the cross-species mapping in METHODS.md 6 independently:

```sh
for a in Q96GW7 P55068 Q28062; do
  curl -s "https://rest.uniprot.org/uniprotkb/$a.txt" | grep -E '^FT   (CARBOHYD|MOD_RES)' -A1
done
```

All three carry an `O-linked (Xyl...) (chondroitin sulfate) serine`
annotation at the homologous position -- human 418, bovine 418, rat 413.

## Adding a sequence

One record per file, named `<ACCESSION>_<protein>_<species>.fasta`. Pull
it from `https://rest.uniprot.org/uniprotkb/<ACCESSION>.fasta` rather
than a secondary database, and add a row to the table above. Then set
`fasta` in `data/targets.py`.

For versican, read METHODS.md 9 first: the V0/V1/V2 isoforms use
different enumerations of the same protein, and getting that wrong is
exactly the error that METHODS.md 6 documents for brevican.
