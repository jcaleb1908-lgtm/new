# Code lists

Written from `code/fnd_config.py` by `python code/test_synthetic.py write-codelists`; do not edit by hand.
Each code is looked up in the CDR's own vocabulary, and dropped if its name does not match the second pattern.

**FND, strict (primary):** F44.4, F44.5, F44.6, F44.7. **Broad (sensitivity S4) adds:** 300.11.
**Repeat rule, both arms:** the same family recorded again 30-365 days after the index date (for a case, any of the four strict codes). **Not FND:** ICD-9 300.13 (dissociative fugue) and 300.12 (amnesia).
**Never a comparator:** any code matching `^(F44(\..+)?|300\.1[0-5]?)$`, or a record carrying only the standard concept of an FND code.

| Family | ICD-10-CM / ICD-9-CM pattern | Name must match |
|---|---|---|
| sym_seizure | `^(R56\.9\|R55\|R40\.4\|780\.39\|780\.2\|780\.02)$` | `convuls\|seizure\|syncope\|awareness` |
| sym_motor | `^(R25(\..+)?\|R26(\..+)?\|R27(\..+)?\|R29\.810\|R47(\..+)?\|M62\.81\|781\.0\|781\.2\|781\.3\|781\.94\|784\.5[0-9]?\|728\.87)$` | `involuntary\|movement\|tremor\|spasm\|fascicul\|cramp\|gait\|walking\|mobility\|unstead\|coordinat\|atax\|facial\|speech\|dysarth\|slurred\|fluency\|aphasia\|dysphasia\|weakness` |
| sym_sensory | `^(R20(\..+)?\|782\.0\|H53\.13[0-9]?\|368\.11)$` | `sensation\|sensibility\|anesthes\|hypoesthes\|paresthes\|hyperesthes\|visual loss` |
| dx_epilepsy | `^(G40(\..+)?\|345(\..+)?)$` | `epilep\|seizure\|spasm\|status\|lennox\|petit mal\|grand mal\|syndrome` |
| dx_ms | `^(G35(\..+)?\|340)$` | `multiple sclerosis` |
| dx_movement | `^(G20(\..+)?\|G24(\..+)?\|G25\.[0-5].*\|332\.0\|333\.[1-8].*)$` | `parkinson\|paralysis agitans\|dyston\|tremor\|myoclon\|chorea\|tic\|torticollis\|blepharo\|orofacial\|athet\|dyskines\|movement\|writer\|torsion\|hemiballism\|cramp` |
| migraine | `^(G43(\..+)?\|346(\..+)?)$` | `migraine\|headache\|vomiting\|abdominal\|ophthalmopleg` |
| stroke | `^(I6[0134](\..+)?\|G45(\..+)?\|43[0145](\..+)?)$` | `hemorrhage\|haemorrhage\|infarct\|occlusion\|stroke\|cerebr\|ischem\|amnesia\|syndrome\|amaurosis` |
| anxiety | `^(F41(\..+)?\|300\.0[0-9]?)$` | `anxi\|panic` |
| depression | `^(F3[23](\..+)?\|296\.[23][0-9]?\|311)$` | `depress\|dysphoric\|remission` |
| ptsd | `^(F43\.1[0-2]?\|309\.81)$` | `post-?\s?traumatic\|posttraumatic` |
| diabetes | `^(E1[01](\..+)?\|250(\..+)?)$` | `diabet` |
| nc_refractive | `^(H52(\..+)?\|367(\..+)?)$` | `refract\|myopia\|hyperm\|hyperop\|astigm\|presby\|accommod\|aniso\|transient\|cylindr\|disorder` |
| nc_skin | `^(D22(\..+)?\|D23(\..+)?\|L82(\..+)?\|216(\..+)?\|702\.1[0-9]?)$` | `nevi\|nevus\|benign\|keratos\|melanocytic\|neoplasm` |

| Procedure | CPT-4 / ICD-10-PCS / ICD-9 pattern | Name must match |
|---|---|---|
| mri_brain | `^(7055[1-3]\|B030.{0,3}\|88\.91)$` | `brain\|mri\|magnetic` |
| ct_head | `^(70450\|70460\|70470\|B020.{0,3}\|BW28.{0,3}\|87\.03)$` | `head\|brain\|tomogra` |
| mri_spine | `^(7214[1246789]\|7215[678]\|B03B.{0,3}\|BR3[079].{0,3}\|88\.93)$` | `spin\|canal\|magnetic` |
| eeg | `^(9581[2369]\|95822\|9595[0136]\|95700\|957(0[5-9]\|1[0-9]\|2[0-6])\|4A[01]0X4Z\|89\.14\|89\.19)$` | `electroenceph\|eeg\|electrical activity\|monitoring` |
| emg_ncs | `^(9586[0134]\|95870\|9588[567]\|9590[03457-9]\|9591[0-3]\|93\.08)$` | `electromyo\|needle\|nerve conduction\|emg\|motor and/or sensory\|conduction` |
| lumbar_puncture | `^(62270\|62328\|009U3ZX\|03\.31)$` | `spinal\|lumbar\|puncture\|tap\|drainage` |

**Antiseizure ingredients:** levetiracetam, brivaracetam, lacosamide, phenytoin, fosphenytoin, zonisamide, oxcarbazepine, eslicarbazepine, perampanel, cenobamate, rufinamide, felbamate, ethosuximide, vigabatrin.

**Encounter classes** (standard visit concepts by name, with descendants): emergency room visit = ed; emergency room and inpatient visit = ed_inpatient; inpatient visit = inpatient; outpatient visit = outpatient; office visit = outpatient; telehealth = outpatient; laboratory visit = ancillary; pharmacy visit = ancillary.
