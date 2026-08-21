##  VARIANT PATHOGENICITY CLASSIFIER - In Progress
!!!Revisit once ISLP foundation is stronger: Why VUS/Conflicting variants get excluded from training rather than treated as a third class — the distinction between a biological label and an epistemic one (uncertainty vs. a true category). Also: multinomial classification as the general case, and the idea of eventually scoring VUS variants with the trained model.

- used hg38 reference genome variants only
- did not filter out data by review status
- removed data that didnt fall into pathogenic or benign classification in some way (likely benign/likely pathogenic included)
- filtered out large indels --> changes >50 bps

Worth distinguishing this from what actually deserves real README weight, though — this is an engineering/operational detail, not a scientific or design decision. The things worth substantive discussion in your Week 4 write-up are the calls that shape what your model actually learned and how trustworthy your results are:

Why you excluded VUS/Conflicting entries (the epistemic-vs-biological distinction)
Why you collapsed to binary rather than multi-class
GRCh38-only, and why build consistency mattered
Your sample size and the deliberate choice to preserve the real 80/20 ratio rather than balance it
Whatever you land on for ReviewStatus
Your random_state choices, for reproducibility


Setup & Instructions
pickle regeneration: This script checkpoints cleaned data to data/cleaned_variants.pkl to avoid re-processing the full 9M-row ClinVar file on every run. Delete this file to force a full regeneration from source.


## LIMITATIONS
File 1: Deduplication may be incomplete. Variants were deduplicated on genomic position after loading variant_summary.txt.gz. Because pandas.read_csv infers dtypes per chunk by default, the Chromosome column ended up holding a mix of Python int and str values (~6% int). Since pandas hashes 1 and '1' differently, duplicate pairs whose members were inferred as different types would not have been matched. The number of missed duplicates was not measured. Reading with dtype={"Chromosome": str} prevents this.