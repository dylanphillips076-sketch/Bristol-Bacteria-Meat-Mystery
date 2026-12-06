# Prompt templates for a bioinformatics pipeline project

Dec 2, 2026 · @dylan

## How to use these templates

These are the prompts I used for my bioinformatics pipeline project, grouped by step. I knew the brief, wrote the code myself, and already knew which parts of each practical needed changing, so each prompt asks a targeted question about a specific function, argument or design choice rather than asking for a finished script.

Every prompt I wrote followed the same pattern:

1. **What the practical did**, with the relevant lines pasted in.
2. **What I need instead, and why**, tied to the brief or to my data (e.g. protein not DNA, reproducible not random, Windows not Linux).
3. **What I've read**, pasted in where relevant (a paper's methods, package documentation, an NCBI help page).
4. **The specific question**: which function or argument does this, how does it work, and what should I check afterwards.

I've left anything specific to the project in `[square brackets]`. Once my own code worked, I used the review prompt below before writing it up.

### Review prompt I used for my own code

```text
The practical code was:
[paste practical lines]

I've adapted it to [what changed and why]. My version is:
[paste your code]

1. Does it do what I intend? Point out any bug or edge case (e.g. wrong indexing, a step that
   silently does nothing, a path that only works from one folder).
2. Is anything I've added unnecessary, or done in a more complicated way than needed?
3. For each change from the practical, give me a one-line justification I could put in a
   README rationale table, or tell me if a change isn't justified.
Don't rewrite the script; comment on it.
```

## 1. Project setup, Git and GitHub

These are the prompts I used to set up the repository and keep it in sync. Most of my lost time came from having two copies of the repo and from Windows line endings reaching a Linux HPC.

### Line endings between Windows and the HPC

```text
I'll edit files in a Codespace and on a Windows PC, pull them with Git on Windows, then send
shell scripts and FASTA files to a Linux HPC ([cluster name]) with scp. I've read that Git on
Windows converts LF to CRLF on checkout, and that Slurm rejects scripts with CRLF.

What would I put in a .gitattributes file so .sh, .fasta, .py and .R files always keep LF
endings, wherever they're checked out? Explain what "text" and "eol=lf" each mean, and whether
files already in the repo change automatically or need re-checking out.
```

### Paths that work however a script is run

```text
In the practicals I used setwd() and relative paths. My scripts will now be run three ways: line
by line in RStudio, with Compile Report (which sets the working directory to the script's folder),
and by someone else who clones the repo.

1. Which R package/function builds paths from the project root instead of the working
   directory, and how does it decide where the root is?
2. I want the same behaviour in Python, where VS Code's "Run Cell" may start in scripts/ rather
   than the repo root. With pathlib, how could I walk up from the current directory until I
   find the folder containing results/?
```

### Keeping several clones in sync

```text
I'll have clones of the same repo in a Codespace, on my laptop and on a university PC. I've
already had a push rejected with "Updates were rejected because the remote contains work that
you do not have locally (fetch first)".

1. What does that message mean, and what routine would stop it happening?
2. Which git pull options merge the remote changes without rebasing and without opening a
   text editor for the merge message?
3. How can I check which clone RStudio has open, and whether a folder is inside OneDrive?
```

## 2. Step 1: Bash data preparation

These are the prompts I used to adapt the practical's catFASTA.sh, which concatenated files in one folder. My files were in one folder per outlet, and I needed the outlet in every header without touching the raw data.

### Looping and filenames

```text
In Bash, I have eight directories named outlet_01 to outlet_08, each containing FASTA files.
Two syntax questions:

1. How can I loop over these numbered directories without typing each name out? Is there a
   shorthand for a numeric range in a for loop, and how does that compare with a glob like
   data/*/ ?
2. Inside the loop I have a variable holding a full file path (e.g. outlet_01/seq050.fasta).
   How do I strip the directory part so I'm left with just the filename, using shell syntax
   rather than an external command?

Please explain how each piece of syntax works rather than writing the script for me.
```

### Editing headers with sed

```text
The practical's catFASTA.sh used grep "^>" to read headers but never changed them. I need every
header to start with its outlet, e.g. >seq014 becomes >outlet_03_seq014, where the outlet is in
a Bash variable, and I must not modify the raw files.

1. In sed's s/pattern/replacement/, how do I anchor the match to the > at the start of the line?
2. My replacement uses a variable: why does it need double quotes not single quotes, and why
   ${outlet}_ rather than $outlet_ ?
3. Should I use sed -i or redirect to a new file, given the raw data must stay untouched?
```

### Avoiding overwritten files

```text
My loop writes every edited file into one folder, combined/. Two outlets could contain files
with the same name (e.g. both have seq001.fasta). What's the simplest naming change so nothing
is overwritten, and what one-line check would confirm I still have [100] sequences at the end?
```

## 3. Step 2: Alignment on the HPC (Clustal Omega and Slurm)

These are the prompts I used to adapt the practical's job script, which aligned five proteins with default settings, to align 100 DNA sequences whose output I then read into R. The Slurm account and the file transfer also differed from the worksheet.

### Clustal Omega options for DNA read into R

```text
The practical's job ran: clustalo -i ~/job_data/TBX1_cat.fasta -o TBX1_out.txt
I'm now aligning 100 DNA sequences of 3,126–3,615 bp and reading the output in R with
ape::read.FASTA(), so the output must be aligned FASTA. I'll also rerun the job if I change the
input.

1. What output format does clustalo use by default, and which option sets FASTA explicitly?
2. Which option tells it the input is DNA rather than letting it guess, and is guessing reliable?
3. clustalo refuses to overwrite an existing output file. Which option allows it?
```

### Slurm account and partition

```text
My practical's script used --account=[worksheet code] and --partition=teach_cpu, but sbatch
now says "Invalid account or account/partition combination specified". I suspect the code
belongs to a different unit.

Which Slurm command lists the accounts and partitions my username is associated with, and how
do I read its output? Then, how could I swap the code in my job script on the HPC with a single
sed command rather than editing in nano?
```

### Transferring files without zip

```text
The worksheet zipped job_data before sending it with scp, but Git Bash on my PC says
"zip: command not found". Which scp option copies a whole directory, and what does a trailing
colon with no path (user@host:) mean as a destination? Also, why might ssh from a GitHub
Codespace time out when the same command works from my PC on the university VPN?
```

### Line endings rejected by sbatch

```text
sbatch says "Batch script contains DOS line breaks (\r\n) instead of expected UNIX line breaks".
The script reached the HPC via git pull on Windows. What one-line command removes the \r
characters on the HPC, and should I also run it on the FASTA input before Clustal Omega reads it?
```

## 4. Step 3: Distances, PCoA, k-means and silhouette (R)

These are the prompts I used to adapt the coronavirus practical's distance, PCoA, k-means and silhouette code. The method carried over almost unchanged; what differed was a gapped alignment, many identical sequences, and figures I had to save for a report.

### Gaps in the distance calculation

```text
The practical ran dist.dna(hCoV19_alignment, model = "JC69") on an alignment with few gaps.
My Clustal Omega alignment has long terminal gaps, because the sequences start and end at
different positions, and I don't want gaps counted as differences.

Which dist.dna() argument controls how gaps are handled, and what's the difference between
removing a gapped column for every pair and removing it only for the pair being compared?
Which one suits terminal gaps like mine?
```

### k-means with identical sequences

```text
The practical tested k = 2:10 with kmeans() on 10 PCoA axes and chose k by mean silhouette
width. Many of my sequences are identical, and for large k kmeans() fails with "more cluster
centers than distinct data points".

How do I count the distinct points in a matrix of PCoA coordinates (allowing for tiny
floating-point differences), so I can cap k automatically? Also, the practical set a seed
before the final k-means but not inside the silhouette loop; where should set.seed() go so
the whole search is reproducible?
```

### Report-ready figures

```text
The practical's PCoA plots were only shown on screen. My brief requires a PCoA coloured by outlet
and another coloured by inferred group, as report figures.

1. Which ggplot2 function saves a plot to a file with a set width, height and dpi?
2. The practical calculated % variance from the positive eigenvalues; how do I put that into
   the axis labels, e.g. "PCoA1 (34.2%)", with paste0() and round()?
3. My outlet is the first part of each FASTA header (outlet_03_seq014). Which base R function
   extracts it with a regular expression?
```

### Interpreting the clustering

```text
My silhouette table is [paste] and k = [5] was chosen. In the PCoA coloured by group, groups
[1, 3 and 4] overlap on axes 1 and 2. k-means used 10 axes.

Can groups that overlap on the first two axes still be genuinely separate? What would I check
(other axes, later BLAST hits) to support keeping k = [5], and what evidence would make me
choose a smaller k?
```

### Plotting further PCoA axes

```text
My PCoA plots only show axes 1 and 2 ([66.7]% and [12.2]%). In the plot coloured by group,
groups [1, 3 and 4] overlap, although k-means used 10 axes. My % variance per axis is
[paste round(variance[1:5], 1)].

1. Is it worth adding a second panel of axes 3 vs 4 to each figure, and what would it show that
   axes 1-2 can't? How many axes might I need to separate k groups?
2. My axis labels are built with paste0() and get overwritten when I reuse axis_x/axis_y. How
   can I write one small function that builds the label for any axis number?
3. Which package puts two ggplots side by side with one shared legend and (a)/(b) tags, and how
   do I set the group colours to match the colours in my tree?
```

## 5. Step 3: Choosing representative sequences

These are the prompts I used to pick one representative sequence per group. I chose the medoid, because it is a real observed sequence and the most central in its group, then checked it was complete.

### Finding the medoid

```text
I've decided to use the medoid of each k-means group as its representative: the sequence with
the smallest mean distance to the others in its group. Unlike a consensus, it's a real
sequence I can translate and BLAST. I have the JC69 distances as a dist object and a data frame
with each sequence's ID and group.

In base R, how do I convert the dist object to a matrix I can index by sequence name, take the
submatrix for one group's members, and pick the name with the lowest row mean? Which apply-style
function would repeat this for every group and return a named vector?
```

### Checking the medoid is complete

```text
My sequences vary in length because of trimming, so the medoid could be one of the shortest and
miss part of the gene. I want evidence that each medoid is also complete.

1. Which ape function removes alignment gaps, so I can measure each sequence's real length?
2. How do I count non-ACGT characters (ambiguous bases) per sequence?
3. With dplyr, how would I list the 5 most central sequences per group with their lengths, to
   check the medoid isn't much shorter than the rest?
```

## 6. Step 4: ORF prediction and translation (Python)

These are the prompts I used to extend the Biopython practical's longest-ORF code (Exercise 8.3), which translated three forward frames. My bacterial genes were of unknown orientation, so I needed the reverse strand, the bacterial genetic code and alternative start codons.

### Reverse strand and genetic code

```text
The practical's loop was:
    for frame in range(3):
        protein = dna_seq[frame:].translate(to_stop=False)
        fragments = str(protein).split("*")
It only searched the forward strand and used table=2 (vertebrate mitochondrial). My sequences
are bacterial and I don't know which strand the gene is on.

1. Which Seq method gives the reverse complement, so I can loop over both strands?
2. Which genetic code table number is the bacterial one, and is it passed with table= ?
3. Biopython warns about a partial codon when the sliced length isn't a multiple of 3. How do
   I trim each frame's slice so it ends on a whole codon?
```

### Alternative start codons

```text
The practical kept the whole stop-to-stop fragment, which includes residues before the true
start. I've read that bacteria also start translation at GTG and TTG, which are read as
methionine when they're the initiation codon:
[paste the passage or source you read]

translate() turns an internal GTG into V and TTG into L, so searching the protein string for "M"
only finds ATG starts. How can I find the first ATG, GTG or TTG in a stop-free fragment by
checking the codons in the DNA, and then set the first residue to M? Would translate(cds=True)
do this for me, and why might it not suit a search across whole fragments?
```

### Mapping ORFs back to DNA coordinates

```text
I want each ORF's start and end on the original sequence, including for reverse-strand ORFs,
so I can report them and save the ORF's DNA. In a frame with offset f, a fragment starts at
amino-acid position p and the ORF starts m residues into it.

Check my reasoning: the 0-based nucleotide start on that strand is f + 3*(p + m). How do I
convert a 0-based [start, end) interval on the reverse complement into 1-based coordinates on
the original sequence? How do I tell whether the fragment ended at a stop or ran off the end?
```

### Running it in cells

```text
I want to run my script in chunks in VS Code, like R Markdown chunks, but markers must still be
able to run it with python scripts/04_orf_prediction.py. How do "# %%" cells work, what extension
and package do I need for "Run Cell", and how does this compare with a Jupyter notebook for
reproducibility and Git?
```

### Is the chosen ORF the real gene?

```text
With ATG-only starts, my ORFs were about [98] aa shorter than the top BLAST hits ([1,089] vs
[1,187] aa), and every sequence begins with GTG or TTG in the same frame with no stop before the
ATG. After accepting GTG/TTG, each ORF spans the whole sequence and matches the hit length.

Is this enough evidence that GTG/TTG is the true start? What else could I check? Separately,
some runner-up ORFs are long and on the opposite strand ([650–702] aa); could high GC content
explain this?
```

## 7. Step 5: BLASTP and choosing references

These are the prompts I used to run BLASTP and choose references. I ran one combined search on the NCBI website and parsed the downloaded XML in Python, which I found faster and more reliable than submitting searches from a script.

### Choosing the database

```text
I'll run one BLASTP search with my [5] predicted proteins on the NCBI website, both to identify
the protein and to pick reference sequences labelled with named species for a phylogeny.
I've read NCBI's descriptions of the databases:
[paste the NCBI help text on ClusteredNR, nr, RefSeq protein and RefSeq Select]

Which database best suits choosing named-species references with taxonomic breadth, and what
would I lose with each alternative? Should I restrict the organism?
```

### Parsing the downloaded XML

```text
I downloaded the results for all queries with "Download All -> XML". I want a table of every hit
with accession, protein name, species, bit score, E-value, % identity and query cover.

1. Which Biopython module reads BLAST XML with several queries, and which attributes hold the
   query name and length, each hit's description and accession, and the HSP's identities,
   alignment length, query start/end, bits and expect?
2. How do I calculate % identity and query cover from those attributes?
3. Only the first query was read. I suspect the file holds several XML documents joined
   together. How could I split the text at each "<?xml" and parse each piece with io.StringIO?
```

### Filtering reference candidates

```text
I want a shortlist of reference candidates per query, keeping only hits with a two-word species
name. The species is in square brackets at the end of each description.

1. Which regular expression captures the text in the final [...] of a description?
2. In pandas, how do I drop rows whose species contains "sp.", "uncultured" or "metagenome",
   genus-only MULTISPECIES entries, hypothetical or partial proteins, and query cover below 90%?
3. How do I keep only the best hit per species within each query (the rows are already sorted
   best first), then the top 15 per query?
```

### Species or genus?

```text
My BLAST summary is [paste]. Several top hits are "MULTISPECIES" entries labelled only with a
genus at 100% identity, while the best named species is lower (e.g. 95%).

What do MULTISPECIES entries represent? Given the gap between the top hit and the next species,
which of my groups can I identify to species and which only to genus? Which group, if any, is a
plausible food-poisoning pathogen?
```

### Choosing the outgroup

```text
My groups belong to two phyla, [Actinomycetota and Bacillota]. I want an outgroup outside both,
with a well-annotated copy of the same protein, e.g. [Escherichia coli K-12]. How do I confirm
the accession on NCBI Protein, and what should I expect in the alignment if the outgroup protein
is much longer than the ingroup proteins ([1,342] vs [~1,180] aa)?
```

## 8. Step 6: Downloading references and aligning the proteins

These are the prompts I used to fetch my chosen references by accession from a CSV, so the download could be repeated, and to adapt my Step 2 job script to align proteins.

### Fetching sequences by accession

```text
In the practical I downloaded sequences from NCBI by hand. My chosen references are now listed by
accession in results/selected_references.csv, and I want the download to be repeatable.

1. Which Biopython module fetches protein FASTA records from NCBI by a list of accessions, and
   which arguments set the database, record type and text mode?
2. Why does NCBI ask for Entrez.email to be set?
3. How can I save the download and skip it if the file already exists?
4. My CSV has WP_013582405 but the fetched record's ID is WP_013582405.1. What's a robust way
   to match them?
```

### Tip labels that survive alignment and tree software

```text
These labels become the tip names in my tree, so they must be informative (species and
accession) but safe for Clustal Omega and R. Which characters cause problems in FASTA IDs and
Newick trees? With re.sub, how do I replace everything except letters, numbers and underscores?
```

### Adapting the job script for proteins

```text
My Step 2 job script aligned DNA with clustalo --outfmt=fasta --force. I'm now aligning [26]
proteins (references, outgroup and my representatives). Which option tells clustalo the input is
protein? Is it a problem to reuse the same job_data folder on the HPC if the file names differ?
And why is my alignment ([1,556] columns) longer than the longest sequence ([1,342] aa)?
```

## 9. Step 7: Phylogeny in R

These are the prompts I used to adapt the coronavirus practical's tree-building workflow (NJ starting tree, `optim.pml`, AIC comparison, bootstraps, outgroup rooting). My changes were protein data and models, reproducible bootstraps on Windows, and tip labels linking the tree to the outlets.

### Reading a protein alignment

```text
The practical loaded hCoV19_alignment from a package as DNA and used dist.dna(model = "JC69")
then nj(). My input is a Clustal Omega protein alignment in FASTA format.

Which phangorn function reads an aligned FASTA file as amino acids, and what argument sets the
data type? dist.dna() only works on DNA, so which function calculates distances between
protein sequences under a protein model, before I pass them to nj() as in the practical?
```

### Getting protein substitution models

```text
The practical compared two DNA models by fitting each with pml() and calculating
AIC(fitJC) - AIC(fitHKY). My data are proteins, and I've read this paper on amino-acid
substitution models, which recommends empirical models such as LG, WAG and JTT:
[paste the abstract or methods section]

How would I get these protein models in phangorn? Is there a function that fits and compares
several models at once by AIC, including versions with gamma rate variation (+G) and invariant
sites (+I)? Its output names the best model as a string like "LG+G(4)+I". How do I turn that
string into the right arguments for pml() and optim.pml(), so the tree is built with exactly
the model that won?
```

### Rate variation the practical didn't use

```text
The practical's models assumed every site evolves at the same rate. RpoB has a highly conserved
core and more variable surface regions, and my tree spans two phyla plus an outgroup. I've read:
[paste a source on rate heterogeneity, e.g. Case et al. 2007's G and I estimates for rpoB]

What do the k and inv arguments of pml() control, and what do optGamma and optInv do in
optim.pml()? Is k = 4 a sensible number of rate categories, and is the inv value only a
starting value that gets optimised?
```

### Reproducible bootstrap values

```text
The practical's bootstrapping was random, so every time the analysis is repeated the bootstrap
values come out slightly different. I'd like anyone who follows my pipeline to get the same
values as me, so it's reproducible. What function could I use to do this, and where in the
script should it go? The practical also used multicore = T. I'm on Windows. Does phangorn's
multicore option work there, and does it affect whether my results are reproducible?
```

### Rooting without an extra package

```text
The practical rooted with OG <- which(nj_tree$tip.label == "MERS-CoV_Camel_Egypt_2016") and
root_node(tree, OG), then added support with clade_support(), both from treesurgeon, which is
installed from GitHub. I want my pipeline to depend only on CRAN packages, so it's easier for
others to run.

Which ape function roots a tree by a tip's index (as found with which()), and what does
resolve.root do? Which phangorn function adds bootstrap support from a list of bootstrap trees
to an existing tree, and what scale are the values on?
```

### Clear, informative tip labels

```text
The practical plotted with plot(tree, cex = 0.6) and nodelabels(). My brief asks for clear,
informative tip labels and for the findings to be related to the food outlets. I have
tree_labels.csv (label, type, group) and groups_by_outlet.csv (outlets x groups, counts).

1. How do I colour each tip by its group (tip.color) and make my representatives bold (font)?
2. How do I match the label table to the order of tips in the tree?
3. How do I build legend text like "Group 5 (outlets 01, 04, 07)" from the outlet table?
4. How do I add a scale bar, and draw the same plot on screen and to a 300 dpi PNG without
   repeating the plotting code?
```

### Bootstrap values clashing with branches

```text
My tree shows bootstrap values with nodelabels(support_text, frame = "none", adj = c(1.1, -0.4)).
Where internal branches are very short, the numbers sit on the vertical branch lines, and
widening the figure only partly helps.

Where does ape store the x/y position of each node after plot.phylo()? How could I use
strwidth() and strheight() with rect() to draw a white box behind each number before text()?
Is showing values as numbers (hiding those below 50) standard, or are coloured symbols preferred?
```

### Figure layout and saving

```text
My tree, scale bar and legend overlap. I want the legend in its own panel below the tree, and one
function that draws the figure on screen, to PNG and to PDF.

1. How does layout() with heights = c(...) split the device into panels, and what do par(mar)
   and xpd = NA change?
2. png() now fails with "unable to start png() device ... unable to open file for writing". What
   usually locks the file on Windows, and how do I close every open graphics device?
3. What units does the 0.2 scale bar show, and is it normal to give them only in the caption?
```

### Interpreting the tree

```text
Here is my tree [attach figure], the BLAST summary [paste] and the groups-by-outlet table
[paste]. Where each group sits, its bootstrap support, and whether that agrees with BLAST: does
this support my identifications to species or genus? Which outlets are implicated for the likely
pathogen, and what are the main limitations (one gene, near-identical close relatives, database
coverage, model assumptions)?
```

## 10. README and documentation

These are the prompts I used while writing the README myself, step by step: the Markdown syntax I needed, and a review of my justifications.

### Reviewing a rationale table

```text
My brief asks the README to explain the rationale for key methodological decisions. Here is my
rationale table for [Step N] and the practical code it adapts:
[paste table]
[paste practical code]

Does each "why" actually justify the change relative to the practical and the brief? Is any row
vague, inaccurate or missing (e.g. something I changed but didn't explain)? Don't rewrite the
table; point to the rows that need work and say why.
```

### Heading links and the course reference

```text
I've put the full course details in a "## Code adaptation" section near the top, and I want
short links back to it, and between steps, wherever I mention a practical. My link
[Step 4](#step-4-orf-prediction-and-translation-(python) doesn't work. How does GitHub build an
anchor from a heading, and what's wrong with mine?
```

### Making it readable on GitHub

```text
My README's Script, Input and Output lines run together, and my [!IMPORTANT] box shows as plain
text in VS Code's preview. How do line breaks work in Markdown? What's the exact syntax for
GitHub alert boxes (including a code block inside one), and for a collapsible <details> section
that contains a code block? Which of these does VS Code's preview not render?
```

### Instructions for people outside my university

```text
Two steps use my university's HPC and a web search with my own RID, so someone outside the
university couldn't repeat them exactly. The outputs are in the repo. What should the README say
so they can still reproduce the analysis (e.g. skip the step, or run Clustal Omega locally), and
what's the convention for placeholders such as <username> in commands?
```

### Pipeline diagram

```text
My README describes seven steps that run in four places (Bash, Blue Pebble HPC, R and Python),
with two manual steps (the BLAST website and choosing references). I want one diagram near the
top showing the order, the script for each step and where it runs.

Does GitHub render Mermaid flowcharts in a README? How do I write one top to bottom, with bold
script names, line breaks inside boxes, and classDef colours for each environment (dashed for
manual steps)? Will VS Code's preview show it?
```

### Software versions and requirements.txt

```text
My README's dependency table still has placeholders. I used Bash, Clustal Omega on the HPC, R with
[ape, cluster, ggplot2, dplyr, here, phangorn, patchwork] and Python with [Biopython, pandas].

1. Which commands print each version, in RStudio, the Codespace terminal and Git Bash?
2. My setup step runs pip install -r requirements.txt, but the file doesn't exist. What should
   it contain, where should it go, and why pin versions with == rather than use pip freeze?
3. What's a simple layout: one table for software and a separate one for R packages?
```

### Layout and readability

```text
My "How to reproduce" section is a run of bold-text steps mixing prose and inline code, with
out-of-date step labels (2a, 2b-3). Another student's README looks much cleaner.

How do heading levels (#, ##, ###) set text size on GitHub, and can I set font size directly?
How do I add space or a divider between sections? Would a summary table (step, what it does,
where it runs, output) followed by one heading, one sentence and one code block per step be
clearer, and what should stay in the detailed step sections instead?
```

## 11. Troubleshooting

These are the general troubleshooting prompts I used for Git, file-path, terminal, BLAST and Codespaces problems. Giving the exact error, what I ran and where, plus my best guess at the cause, got me the fastest answers.

| Problem | Prompt |
| --- | --- |
| Push rejected ("fetch first") | "My push was rejected with \[paste\]. I think another clone pushed first. Which pull options merge without rebasing or opening an editor, and what do I do if it reports a conflict?" |
| File missing from GitHub | "\[File\] is on \[PC\] but not on GitHub. git status says \[paste\] and git log --oneline -3 says \[paste\]. Is it uncommitted, unpushed, or in a different clone?" |
| Two copies of the project | "normalizePath(here::here()) shows \[OneDrive path\] but my repo is at \[local path\]. I think RStudio's \~ is my synced Documents folder. How do I open the local clone as the project and retire the other safely?" |
| Script can't find a file | "read.FASTA() fails with \[paste\]. getwd() is \[path\]. I think Compile Report changed the working directory. Would here() fix it, and why?" |
| Pasted commands misbehave | "After pasting several lines, Git Bash shows ^\[\[200\~ / PowerShell shows a >> prompt. What's happening, and how do I get back to a normal prompt?" |
| Remote BLAST very slow | "NCBIWWW.qblast warns the request has taken over 10 minutes. Is that an error? Would one combined search on the website, parsed from the downloaded XML, be more reliable?" |
| Codespace storage used up | "GitHub says my Codespaces storage allowance is used. Do stopped codespaces count? How do I free space without losing unpushed work?" |
| Slow step | "\[Step\] has been running \[time\] on one core. How can I tell it's still working, and is there anything I can safely change to speed it up?" |

### General debugging prompt

```text
I ran [command] in [Codespace / Git Bash / RStudio / the HPC] from [folder]. Full output:
[paste output]

My guess is [cause]. Am I right? What's the smallest fix, and does anything I've already done
need undoing or rerunning?
```

## 12. Writing the report

These are the prompts I used while writing the 1,500-word report: to plan its structure, find and check sources, and get feedback on my own paragraphs. For the Methods I asked for a first draft from my own pipeline details, which I then rewrote.

### Structuring the report around the brief

```text
The brief asks four questions: [how many groups and at which outlets; what protein; which taxa;
how the evidence supports the likely pathogen and outlets]. My limit is [1,500] words.
How should I split the words between Introduction, Methods, Results and Discussion, and which
figure or table answers each question? Is an abstract usually counted in the word limit?
```

### Finding references

```text
For my Introduction I need sources for [the burden of foodborne illness in the UK; meat as a
common vehicle; long-term effects of food poisoning on the gut; conserved single-copy genes such
as rpoB for bacterial identification]. Search for peer-reviewed papers or official reports (FSA,
UKHSA), give the full citation and DOI for each, and quote the sentence that supports my point so
I can check it before citing. Tell me if a claim I want to make (e.g. "permanent" gut changes)
goes further than the evidence.
```

### Feedback on my own paragraphs

```text
Here is a paragraph from my [Introduction]:
[paste paragraph]

Point out inaccurate terms (e.g. is "conserved domain" right here?), vague phrasing and claims
that go beyond the cited source. Explain each problem before suggesting any rewording.
```

### Drafting the Methods

```text
Here are the details of my pipeline: [tools, versions, parameters and decisions for each step].
Help me draft a ~300-word Methods section in the past tense, which I will rewrite in my own words.
Mark anything I need to check with [square brackets], leave details that belong in the README
out, and list the software papers I should cite. How should I justify choosing the medoid as
each group's representative?
```

### Citations in Word

```text
I manage references in Zotero and my report is in Word on the web. Can I add Zotero citations
there, and if not, what are my options? Once I have desktop Word, how do I install the Zotero
add-in and set the citation style for the document?
```

### Figures that stay sharp in Word

```text
My tree figure is a [9 x 10] inch PNG saved at 300 dpi from base R, but it looks soft once inserted
into my Word report, where the text column is only about 6.3 inches wide. My other figures are
ggplots saved with ggsave().

1. Why does an image look blurred when Word scales it down, and which Word setting stops images
   being compressed on insert?
2. Is it better to regenerate each figure at its final display size rather than letting Word
   rescale it, and what would that mean for my cex and font sizes?
3. Can I export a base R plot built with layout() as SVG so it stays vector, and does Word
   support that format?
4. How do I trim the white margin around the plot and keep the caption attached to the figure?
```
