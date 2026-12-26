# Topic 36 — run guide

One run, one entrypoint, in topic 36's own Workbench. Read
[PROTOCOL.md](PROTOCOL.md) first: it fixes the question, the single primary contrast, the model and the six gates,
and it was written before any association was fitted. Nothing in this guide may be changed in response to a result.

**Workspace.** `aou-36-apoe-local-ancestry`, the investigator's matching dedicated workspace. Do not run this in the
UTI workspace or any other project's, and do not reuse another project's CDR prefix or bucket because it appears in
an example here. Controlled Tier CDR v9 `C2025Q4R6`.

**What this run can produce.** A gate table and, only if every gate passes, one primary contrast with three
secondaries and five sensitivities. The design gate is expected to be challenging: see PROTOCOL.md section 5. A HOLD
is a completed design result, not a failed run, and no gate may be relaxed to avoid one.

---

## 1. Clone reviewed main into a fresh folder

In this workspace's terminal:

```bash
cd ~ && git clone https://github.com/jcaleb1908-lgtm/new.git repos/new-36-$(date +%Y%m%d)
```

Updating a clone you already trust instead: `git pull --ff-only` only, never a merge or a rebase.

## 2. Verify the checkout before anything else

```bash
cd ~/repos/new-36-$(date +%Y%m%d) && git branch --show-current && git status --porcelain && git log --oneline -1
```

Expect `main`, no output from `status`, and the HEAD recorded in `RUN-QUEUE-DEC25.md`. A different HEAD, a dirty
tree or a detached head stops the run until it is resolved: an older checkout can carry retired screening cells.

## 3. Run the offline test

```bash
python topics/36-apoe-local-ancestry/code/test_synthetic.py
```

Free, queries nothing, touches no participant data. It must pass before the cell is run.

## 4. Confirm this workspace's own resources

```bash
wb resource list
```

Confirm, from this workspace's own list: the linked v9 CDR `C2025Q4R6`; the bucket or app directory this run may
write to; the FLARE local-ancestry release; `aux/ancestry/ancestry_preds.tsv` for the principal components; and the
relatedness manifest. The cell verifies the variants, the phase and the relatedness manifest itself and stops if any
of them is wrong, but it cannot tell you that you are pointed at the wrong workspace.

## 5. Read and approve the protocol

The runner stops before any query unless the attestation in PROTOCOL.md section 8 is supplied. Setting it is your
statement that you have read that exact protocol version and approve its question, estimand, thresholds and cost
limit. The two values are deliberately not written out in this guide; take them from PROTOCOL.md section 8.

## 6. Start a fresh kernel and run the cell

A stale kernel keeps an old copy of the topic's modules, so restart it rather than re-running in place. Then one
cell, with this workspace's own values and a fresh `NOTEBOOK` name:

```python
REPO = "/home/jupyter/repos/<the folder from step 1>"
BUCKET = "<this workspace's bucket resource>"; OUT_DIR = ""; CDR = ""; MAX_GIB = 120
STAGE = "topic"; TOPIC = "V36A_apoe_association"; NOTEBOOK = "<fresh name>"; REFRESH = False
V36_PROTOCOL_VERSION = "<from PROTOCOL.md section 8>"
V36_INVESTIGATOR_REVIEWED = <from PROTOCOL.md section 8>
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

`TOPIC` must be exactly `V36A_apoe_association`. The retired screening cell and the bare topic number are both
refused by the runner, and the legacy root cells are not current run instructions.

## 7. Read the output in this order

| table | what it is |
|---|---|
| 1–2 | the two variants against their declared provenance, and the release's own annotation |
| 3 | how genotypes, ancestry and relatedness were read |
| 4–6 | the endpoint, covariate and design gates, verdicts only |
| 8 | the primary contrast, with the three secondaries beside it |
| 9 | the five prespecified sensitivities |
| 10 | what the run scanned, what it cost at list price, and what it decided |

The gate tables carry no participant counts and no coverage shares by construction: count rows are blanked and only
coarse non-count design quantities remain. `error_category` is one of a fixed allowlist and `error_detail` is at most
an exception class name. `internal_error` means this code has a bug and is **not** a finding about the data.

## 8. Release is a separate step

Nothing leaves this workspace because the run finished. The internal tables stay here. Only
`<output root>/new_runs/<NOTEBOOK>/tables/ALL_TABLES.txt` is a candidate, and only after you personally review every
table, figure, caption, denominator, overlapping subgroup and earlier proposed release together for direct and
cross-table subtraction leaks, under PROTOCOL.md section 7 and the repository's release rule. Automated suppression
is necessary, not sufficient. If the run HOLDs or is blocked, only the categorical gate status may be reported — no
raw error text, no partial numbers. You alone make the egress affirmation.
