# Code-only audit — 2026-12-25

*Superseded in two points by protocol section 14 (2026-12-26): transcript version .6 is also accepted, and missing or
ambiguous tables stop the setup instead of failing a gate.*

No Workbench query or real-result review was performed. This is a pre-execution implementation audit against the
existing protocol, not a new estimand, changed claim/floor, or analysis result.

- Exact reference gate: versioned MANE transcript only, valid chromosome 19 variant keys, distinct-position reference
  agreement, valid consistent variant counts, and known accession versions. Official public UniProt Q9UM47-1
  cross-references independently verified: ENST00000263388.7 / ENSP00000263388.1 and NM_000435.3 / NP_000426.2
  (https://rest.uniprot.org/uniprotkb/Q9UM47.json). Reject position zero and mismatched versioned proteins.
- Linkage: primary exposure coverage validated independently; invalid participant keys stop. Linker-only coverage
  cannot rescue exposure loss. Q2 and S7 are explicitly not run when linker-only group linkage is incomplete.
- Clinical code precedence: ICD source overrides a conflicting standard mapping; a specifically named SNOMED source
  is accepted directly, and a broad mapping of I67.850 does not create CADASIL in unrelated source records.
- Supporting model: complete-case event support, binary sex contrast without recoding missing/other as male, full rank,
  diagnostics, and separate release suppression. The primary descriptive estimand is unchanged.
- Final release only: no denominator in gate prose; bind rendered counts to the exact cleared cells; confirm earlier
  export history; retain an internal fit when safe release is not possible. Re-render after a verified no-earlier-export
  declaration without additional extraction. Resolve the exact linked v9 CDR instead of a hardcoded previous workspace.

Synthetic tests exercise both variant-person storage layouts, translated real SQL, source precedence and named
SNOMED sources, strict transcript/protein gating, non-rescuable primary linkage, missing linker-only sensitivity,
complete-case support, linked CDR selection, and final release attack/attestation paths.

Investigator/PI signature, actual CDR schema, resource availability, cohort sufficiency, real numerical results,
and manual final export review remain unverified.
