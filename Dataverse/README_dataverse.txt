================================================================================
README: NRSC_510_IPV_BI Dataverse
================================================================================

Project title:     Identifying Biomarkers and Neurocognitive Function to Improve
                   Diagnostic Accuracy for Brain Injury in Survivors of Intimate
                   Partner Violence
Author:            Courtney McCabe
Course:            NRSC 510, University of British Columbia
Affiliated lab:    Wellington Lab
Dataverse:         https://demo.borealisdata.ca/dataverse/courtmccabe
GitHub repository: https://github.com/court-mccabe/NRSC_510
License:           CC0 1.0 Universal (Public Domain Dedication), see Section 9
README last updated: December 1, 2026

--------------------------------------------------------------------------------
DISCLAIMER
--------------------------------------------------------------------------------
All data in this Dataverse are SIMULATED. The dataset was generated to mirror
the structure, variable types, and approximate distributions of a real
prospective cohort study (the ASCEND-IPV Biomarkers study), but it does not
represent real participants or real clinical outcomes. No clinical, diagnostic,
biological, or treatment conclusions should be drawn from any file here. The
files are shared for methodological development, statistical training, and
reproducibility purposes only.

This README describes what each file is and where it is located. It does not
report or interpret analysis results.

--------------------------------------------------------------------------------
CONTENTS OF THIS README
--------------------------------------------------------------------------------
  1. Project overview
  2. How this Dataverse relates to the GitHub repository
  3. Dataverse organization and file index
  4. File naming conventions
  5. Key attributes of the data
  6. Accessing and opening the files
  7. Steps to replicate
  8. Organization limitations, notes, and known issues
  9. License and justification
 10. How to cite
 11. References
 12. Acknowledgments and contact

================================================================================
1. PROJECT OVERVIEW
================================================================================
Intimate partner violence (IPV) is a leading cause of traumatic brain injury
(TBI), yet IPV-caused brain injury (IPV-BI) remains underrepresented in TBI and
Alzheimer's Disease and Related Dementias (ADRD) research. This NRSC 510 course
project investigates whether plasma biomarker profiles and neuropsychological
performance indicate elevated risk of long-term neurological and psychological
impairment in IPV-BI survivors, and whether this risk differs between acute and
chronic timepoints.

The real ASCEND-IPV cohort data are not available for public use and are not
included here. A simulated dataset was built instead, using the study's
structure, the Alamar NULISAseq Neuro 220 panel, published normative
neuropsychological values, and predicted cohort outcomes. This allows the full
analysis workflow to be built and shared openly with no risk to participants.

The analysis compares three study groups: Acute/Subacute IPV-BI,
Acute/Subacute non-IPV-BI, and Chronic IPV-BI.

================================================================================
2. HOW THIS DATAVERSE RELATES TO THE GITHUB REPOSITORY
================================================================================
  DATAVERSE (this site): course submissions (project proposal and
  presentations), the simulated input dataset, the cleaned dataset, and the
  outcome files (tables, figures, and exported results). No analysis scripts
  are stored here.

  GITHUB (https://github.com/court-mccabe/NRSC_510): all R scripts, the
  biomarker panel annotation file (Neuro_220_Panel.csv), a copy of the v7
  simulated dataset, and the code README. The GitHub README documents the
  folder layout, the run order of the scripts, the software and package
  versions used (R 4.6.1, RStudio 2026.8.2.200, and all R packages), the
  checkpoints and expected values for confirming each script ran correctly,
  and the documented limitations of the methods.

A copy of the current GitHub README (updated December 1, 2026) is stored here as
dataset GITHUB_readme (https://doi.org/10.80240/FK2/C77IAZ). The GitHub
repository is the live version; if the two ever differ, use GitHub.

================================================================================
3. DATAVERSE ORGANIZATION AND FILE INDEX
================================================================================
The Dataverse (NRSC_510_IPV_BI) lists 12 datasets: 11 contain files and 1
(Simulated_Dataset_NRSC_510) is an empty record that should not be used. Each
dataset has its own DOI. Datasets are grouped below by purpose, with the
Borealis version number and date. Milestones refer to the GitHub scripts:

  Milestone 1 = Scripts/cleaning_summary_v3.R
                (data cleaning and intake summaries)
  Milestone 2 = Scripts/group_comparisons_milestone_2.R
                (group comparisons)
  Milestone 3 = Scripts/heatmap_volcano_milestone_3_v2.R
                (biomarker group differences)
  Milestone 3 supplement = Scripts/volcano_plots_group_comparison.R
  Milestone 4 = Scripts/neuropsych_biomarker_milestone_4.R
                (neuropsychology and biomarker association)

--------------------------------------------------------------------------------
3A. COURSE SUBMISSIONS
--------------------------------------------------------------------------------

Dataset: Project Proposal: Identifying Biomarkers and Neurocognitive Function
         to Improve Diagnostic Accuracy for Brain Injury in Survivors of
         Intimate Partner Violence (version 1, Oct 1, 2026)
DOI:     https://doi.org/10.80240/FK2/9PZQJG
  NRSC_510_Project_Proposal.pdf
      Original NRSC 510 project proposal (due October 2, 2026): background,
      research question, dataset description, and analysis plan.

Dataset: Update_Presentation_1 (version 1, Nov 2, 2026)
DOI:     https://doi.org/10.80240/FK2/YFELMR
  C_McCabe_Update_Presentation.pdf
      Project update presentation summarizing progress on the milestones.

Dataset: Final_Presentation (version 1, Dec 1, 2026)
DOI:     https://doi.org/10.80240/FK2/8GWOV4
  NRSC510_Final_Presentation_updated_v4.pptx
      Final project presentation for NRSC 510 (PowerPoint), including the
      backup slides.

--------------------------------------------------------------------------------
3B. INPUT AND CLEANED DATA
--------------------------------------------------------------------------------

Dataset: IPB_simulated_data_v7 (version 1, Nov 26, 2026)
         (the title has a typo: "IPB" should read "IPV"; see Section 8)
DOI:     https://doi.org/10.80240/FK2/BEBFMO
  IPV_cohort_simulated_v7.xlsx
      The simulated cohort (version 7). This is the input to the first script
      and the only version used in the analysis. Sheets:
        README              Notes from the simulation (see Section 8).
        Acute_Subacute      46 participants within 30 days of the incident
                            (23 IPV-BI, 23 non-IPV-BI); 376 columns.
        Chronic             20 IPV-BI participants, 6 months to more than
                            10 years after the incident; 376 columns.
        Data_Dictionary     Definitions for every variable.
        Parameters_Sources  Each simulation parameter, the value used, and
                            its literature source or "SIMULATION CHOICE".
        Group_Summary       Group summary table.
        Panel_Targets       Annotation for each biomarker column (column ID,
                            target name, UniProt ID, hallmark of
                            neurodegenerative disease) and the effect built
                            into the simulation for each target.

Dataset: IPV_RDS_clean (version 2, Nov 27, 2026)
DOI:     https://doi.org/10.80240/FK2/H0ZCFZ
  ipv_cohort_clean.rds
      Cleaned and recoded cohort (R data file; 66 rows, 2,393 columns),
      produced by Milestone 1 from IPV_cohort_simulated_v7.xlsx. Milestones 3
      and 4 add the plate quality control flag (qc_pass_all) and the TOMM
      validity flag (tomm_flag). Version 2 is the current version.

--------------------------------------------------------------------------------
3C. OUTCOME DATA: TABLES
--------------------------------------------------------------------------------

Dataset: intake_summary_tables (version 1, Nov 2, 2026)
DOI:     https://doi.org/10.80240/FK2/8HB7ZD
  intake_summary_tables.xlsx
      Produced by Milestone 1. Intake summary tables by study group:
      demographics, IPV-BI exposure history, symptomatology, substance use,
      and psychiatric diagnoses. (Copies are also stored in the next two
      datasets; see Section 8.)

Dataset: demographic_clinical_comparisons (version 2, Nov 27, 2026)
DOI:     https://doi.org/10.80240/FK2/VKZ5TA
  Contains 12 files. HTML files open in any web browser.

  Intake tables (Milestone 1, descriptive only):
    Table_1_demo.html         Demographics by study group.
    Table_2_incident.html     Incident characteristics by study group.
    Table_3_substance.html    Substance use by study group.
    Table_4_lifetime.html     Lifetime IPV-BI exposure history by study group.
    Table_5_nonneuro.html     Non-neurological symptoms by study group.
    Table_6_neuro.html        Neurological symptoms by study group.
    Table_7_psych.html        Psychiatric diagnoses by study group.
    intake_summary_tables.xlsx  Same tables in one Excel workbook.

  Group comparison tables (Milestone 2):
    Categorical_demo.html       Comparison of categorical demographic
                                variables across study groups.
    mechanism_comparison.html   Comparison of injury mechanisms (head impact
                                and strangulation) across study groups.
    non_neuro_vs_neuro.html     Comparison of neurological and
                                non-neurological symptoms across study groups.
    substance_use_psych.html    Comparison of substance use and psychiatric
                                diagnoses across study groups.

Dataset: xlsx_export_data (version 1, Nov 26, 2026)
DOI:     https://doi.org/10.80240/FK2/2OABNQ
  Contains 4 files.

  results_Acute_IPV_vs_NonIPV_v9.csv
  results_Chronic_IPV_vs_NonIPV_v9.csv
  results_Chronic_vs_Acute_IPV_v9.csv
      Produced by Milestone 3. One table per group contrast, with one row per
      biomarker (221 rows) and 13 columns:
        protein, hallmark, hallmark_abbrev,
        limma_logFC, limma_p_raw, limma_adj_p, limma_sig, limma_direction,
        mw_logFC, mw_p_raw, mw_adj_p, mw_sig, mw_direction
      "limma_" columns come from limma linear models and "mw_" columns from
      the Mann-Whitney cross-check. "_adj_p" columns are Benjamini-Hochberg
      adjusted p-values.

  milestone4_results.xlsx
      Produced by Milestone 4. One workbook with 13 sheets: Notes,
      Top 10 Correlations, Cognitive Group Tests, Psychiatric Group Tests,
      Biomarker All Neuropsych, Biomarker Cognitive, Biomarker Psychiatric,
      Biomarker Exposure, Within Group Correlations, Regression Cognitive,
      Regression Psychiatric, Within Group Regression, Targeted Regression.
      The Notes sheet explains how to read each sheet.

--------------------------------------------------------------------------------
3D. OUTCOME DATA: FIGURES
--------------------------------------------------------------------------------

Dataset: Heatmap_Volcano_Cog_Data (version 1, Nov 26, 2026)
DOI:     https://doi.org/10.80240/FK2/5MGE1T
  Contains 22 files (21 PNG figures and 1 Excel workbook).

  Group comparisons (Milestone 2):
    Age_Comparison_R.png
        Boxplot of age by study group.

  Biomarker heatmaps (Milestone 3):
    heatmap_A_all_proteins_individual_v2.png
        All proteins, one column per participant.
    heatmap_B_all_proteins_group_means_v2.png
        All proteins, one column per study group (group means).
    heatmap_C_sig_proteins_group_means_v2.png
        Proteins meeting the script's significance threshold, group means.
    heatmap_D_sig_proteins_individual_v2.png
        Proteins meeting the script's significance threshold, one column per
        participant.

  Biomarker volcano plots (Milestone 3), one per contrast:
    volcano_primary_Acute_IPV_vs_NonIPV_v2.png
    volcano_primary_Chronic_IPV_vs_NonIPV_v2.png
    volcano_primary_Chronic_vs_Acute_IPV_v2.png
        Threshold: Benjamini-Hochberg adjusted p < 0.05.
    volcano_exploratory_Acute_IPV_vs_NonIPV_v2.png
    volcano_exploratory_Chronic_IPV_vs_NonIPV_v2.png
    volcano_exploratory_Chronic_vs_Acute_IPV_v2.png
        Threshold: Benjamini-Hochberg adjusted p < 0.20.

  Biomarker volcano plots colored by study group (Milestone 3 supplement):
    volcano_group_Acute_IPV_vs_NonIPV_v15.png
    volcano_group_Chronic_IPV_vs_NonIPV_v15.png
    volcano_group_Chronic_vs_Acute_IPV_v15.png

  Neuropsychology and biomarker association (Milestone 4):
    violin_cognitive.png
        Distribution of standardized cognitive scores by study group.
    violin_psychiatric.png
        Distribution of standardized psychiatric scores (PCL-5, PHQ-9, NSI)
        by study group.
    heatmap_regression_all_proteins.png
        Heatmap of linear regression results for all proteins across the
        13 neuropsychological outcomes.
    volcano_regression_AcuteIPVBI.png
    volcano_regression_AcuteNonIPVBI.png
    volcano_regression_ChronicIPVBI.png
        Volcano plots of protein and outcome regressions within each study
        group.
    scatter_targeted.png
        Scatter plots for the targeted (hypothesis-driven) protein and
        outcome pairs.

  Other:
    intake_summary_tables.xlsx
        Copy of the Milestone 1 workbook.

--------------------------------------------------------------------------------
3E. DOCUMENTATION
--------------------------------------------------------------------------------

Dataset: GITHUB_readme (updated Dec 1, 2026)
DOI:     https://doi.org/10.80240/FK2/C77IAZ
  README.md
      Copy of the GitHub repository README (current folder layout, run order,
      package versions, and expected values). The live version is on GitHub.

Dataset: README_dataverse (updated version of the version 2 published Nov 27)
DOI:     https://doi.org/10.80240/FK2/Z6N5RR
  README_dataverse.txt
      This file.

--------------------------------------------------------------------------------
3F. RETIRED RECORD (DO NOT USE)
--------------------------------------------------------------------------------

Dataset: Simulated_Dataset_NRSC_510
DOI:     https://doi.org/10.80240/FK2/H5K5ZU
  Contains no files. Its files were deleted because it was an early version
  of the simulated cohort that is not used in the analysis. The record remains
  in the listing. Use IPB_simulated_data_v7 (Section 3B) instead.

================================================================================
4. FILE NAMING CONVENTIONS
================================================================================
Study groups and contrasts
  Contrast names used in file names:
    Acute_IPV_vs_NonIPV     Acute IPV-BI vs Acute non-IPV-BI (primary)
    Chronic_vs_Acute_IPV    Chronic IPV-BI vs Acute IPV-BI (secondary)
    Chronic_IPV_vs_NonIPV   Chronic IPV-BI vs Acute non-IPV-BI (tertiary)
  Group names used in Milestone 4 file names:
    AcuteIPVBI, AcuteNonIPVBI, ChronicIPVBI

Version suffixes
  _v7     (dataset) Version 7 of the simulated cohort. Earlier versions
          (v1 to v6) are not included and should not be used.
  _vN     (figures and results tables) A run label increased by hand each
          time a script was re-run, so earlier outputs were not
          overwritten. Only the most recent run of each figure family
          is included on this Dataverse.

File name prefixes
  Table_N_<topic>       Milestone 1 intake summary tables, numbered 1 to 7.
  heatmap_<A-D>_        Milestone 3 heatmap variants (see Section 3D).
  volcano_primary_      Volcano plot at adjusted p < 0.05.
  volcano_exploratory_  Volcano plot at adjusted p < 0.20.
  volcano_group_        Volcano plot colored by study group.
  volcano_regression_   Milestone 4 within-group regression volcano plot.
  results_              Milestone 3 per-contrast results table.
  violin_               Milestone 4 score distribution plot.

Group colors (identical in every figure)
  Acute IPV-BI       #E41A1C (red)
  Acute non-IPV-BI   #377EB8 (blue)
  Chronic IPV-BI     #984EA3 (purple)

Variable names
  Variable names follow the prefixes in the Data_Dictionary sheet of
  IPV_cohort_simulated_v7.xlsx, for example incident_*, head_mech_*,
  strang_sign_*, neuro_sx_*, non_neuro_sx_*, substance_*, dx_*, and NPQ_*.

================================================================================
5. KEY ATTRIBUTES OF THE DATA
================================================================================
Data type:       Simulated, continuous, categorical, cross-sectional,
                 participant-level data.
Sample size:     66 simulated participants.
Study groups:    Acute/Subacute IPV-BI (n = 23), within 30 days of incident
                 Acute/Subacute non-IPV-BI (n = 23), within 30 days of incident
                 Chronic IPV-BI (n = 20), 6 months to more than 10 years
                 after incident
                 There is no chronic non-IPV-BI group.
Group assignment: IPV-BI or non-IPV-BI, assigned at clinical intake.
Reference design: ASCEND-IPV study protocol (BMJ Open 2025,
                 doi:10.1136/bmjopen-2024-098025). Only the structure is
                 taken from the study; all values are simulated.

Variable categories:
  - Demographics: age, sex, gender, ethnicity, education, height, weight,
    sexual orientation, assailant relationship.
  - Incident timing: days since injury or incident.
  - IPV-BI exposure history: incident type (incident_*), head impact
    mechanisms (head_mech_*), strangulation signs (strang_sign_*), historic
    head impact and strangulation counts, months since first event, BISA and
    HELPS exposure measures.
  - Symptoms: neurological (neuro_sx_*) and non-neurological
    (non_neuro_sx_*) symptoms at intake, each with presence (No, Unknown,
    Yes), days to resolution, and a persistence flag.
  - Substance use: substance_* columns on a 5-level frequency scale.
  - Psychiatric diagnoses and related variables: dx_* columns, suicidal
    ideation, substance use as coping, sleep disturbance.
  - Neuropsychological measures: RAVLT, TMT-A and TMT-B, TOPF, COWA, SDMT,
    WAIS PSI and WMI, TOMM, PCL-5, PHQ-9, NSI.
  - Plasma biomarkers: 222 NPQ_<target> columns from the Alamar NULISAseq
    Neuro 220 panel, stored as log2-scale NPQ values, not z-scores (see
    Section 8). The target MSLN is excluded from modeling, so the results
    tables contain 221 proteins.
  - Plate quality control: nc_*, ic_*, ipc_* columns (negative control,
    internal control, inter-plate control).

Missing data:    Neuropsychological measures: about 4% per variable, missing
                 completely at random by design.

Simulation parameters: Every parameter, the value used, and its source (or
"SIMULATION CHOICE" where no literature source applies) is recorded in the
Parameters_Sources sheet of IPV_cohort_simulated_v7.xlsx. Full citations are
in Section 11.

================================================================================
6. ACCESSING AND OPENING THE FILES
================================================================================
All datasets are public. No account, login, or data use agreement is needed to
view or download any file. Download files one at a time or as a ZIP from each
dataset's Files tab. Each dataset can be opened from its DOI link in Section 3.
This simulated dataset is separate from the real ASCEND-IPV cohort data.

File formats and software
  .xlsx   Microsoft Excel, LibreOffice Calc, or R (readxl package).
  .csv    Any spreadsheet program or text editor; R (readr package).
  .rds    R only: readRDS("ipv_cohort_clean.rds").
  .html   Any web browser.
  .png    Any image viewer.
  .pdf    Any PDF reader.
  .pptx   Microsoft PowerPoint or LibreOffice Impress.
  .md     Any text editor, or view rendered on GitHub.

Tabular files on Borealis
  Borealis converts uploaded CSV files to tab-delimited (.tab) format for
  online preview, so the three results_*_v9.csv files display as
  "Tab-Delimited". To get the file exactly as uploaded, choose
  Download > Original File Format. Each file's checksum is shown on its
  Borealis page for confirming a complete download.

================================================================================
7. STEPS TO REPLICATE
================================================================================
Analysis outputs. The tables, figures, and results files in this Dataverse can
be regenerated from the simulated dataset with the scripts on GitHub. Follow
the GitHub README sections "Steps to replicate" (software, packages, run
order) and "Check your run against known outputs" (expected values).

Before running, update the file paths. The scripts use the author's own paths
(for example setwd("C:/NRSC_510"), the input file in Milestone 1, the panel
file in Milestone 3, and the output_dir lines). The GitHub README lists the
lines to change.

Input data. Download IPV_cohort_simulated_v7.xlsx from dataset
IPB_simulated_data_v7 (https://doi.org/10.80240/FK2/BEBFMO) and place it in
the "Simulated Data" folder of your project; the GitHub repository already
contains a copy. To skip Milestone 1, download ipv_cohort_clean.rds (version 2)
from dataset IPV_RDS_clean (https://doi.org/10.80240/FK2/H0ZCFZ) and place it
in the project root folder, where the scripts read it.

Expected differences when regenerating:
  - Milestone 2 computes some Fisher's exact p-values by Monte Carlo
    simulation with no fixed random seed, so these p-values can differ
    slightly between runs.
  - Point jitter (Milestone 4 violin plots) and label placement (volcano
    plots) are randomized, so figure layout can differ slightly while
    showing the same data.
  - The _vN run labels on regenerated figures depend on the run_label
    value set in the script.

================================================================================
8. ORGANIZATION LIMITATIONS, NOTES, AND KNOWN ISSUES
================================================================================
Organization limitation
  I published each dataset as I worked through the semester, so files were
  uploaded in the order each milestone produced them. Rearranging the
  subfolders and datasets was not possible afterwards without restarting from
  scratch. As a result:
    - related files are spread across several datasets instead of sitting in
      one folder structure that mirrors the GitHub repository;
    - a few files are stored in more than one dataset;
    - dataset titles and the empty record could not be fixed.
  The file index in Section 3 is the guide to where everything is. This is a
  limitation of my organization. If I use this format again, I will plan the
  dataset and folder structure before publishing anything.

Notes and known issues
  - Dataset title typo: "IPB_simulated_data_v7" should read
    "IPV_simulated_data_v7". The file inside is correctly named
    IPV_cohort_simulated_v7.xlsx.
  - Empty record: Simulated_Dataset_NRSC_510 (DOI 10.80240/FK2/H5K5ZU)
    contains no files and should not be used (Section 3F).
  - Duplicate files: intake_summary_tables.xlsx is stored in three datasets
    (intake_summary_tables, demographic_clinical_comparisons, and
    Heatmap_Volcano_Cog_Data).
  - Outdated labels inside the workbook: the README sheet and the
    Data_Dictionary row for NPQ_<analyte> in IPV_cohort_simulated_v7.xlsx
    still describe the biomarkers as standardized (z-score) NPQ. The values
    are log2 NPQ (about 6 to 20), as described in this README.
  - Hosting: this Dataverse is on demo.borealisdata.ca, the Borealis
    demonstration server used for this course.

================================================================================
9. LICENSE AND JUSTIFICATION
================================================================================
License: CC0 1.0 Universal (Public Domain Dedication)
         https://creativecommons.org/publicdomain/zero/1.0/

All datasets in this Dataverse are released under CC0 1.0, as shown in the
License/Data Use Agreement field of each dataset.

Justification:
  - No participant data: every value is simulated, so the files contain no
    personal, health, or identifying information about real people and no
    privacy or consent restrictions require a more limited license.
  - Maximum reuse: CC0 places the data in the public domain, so anyone can
    copy, modify, and reuse the files, including to test the code or adapt
    the workflow, without conditions or permission requests. This fits the
    aim of open, reproducible science.
  - Simple to combine: CC0 adds no attribution or share-alike terms, so the
    files can be merged with other datasets or used in teaching materials
    without license conflicts.
  - Repository standard: CC0 1.0 is the default license in the Dataverse
    software that Borealis runs on, and is widely used for open research data.

CC0 does not legally require attribution. Following scholarly norms, users
are asked to cite the dataset (Section 10) and to state clearly that the data
are simulated and not suitable for clinical interpretation.

================================================================================
10. HOW TO CITE
================================================================================
Each dataset can be cited with the citation shown on its Borealis page (also
listed in Section 11). To cite the project as a whole:

  McCabe, C. (2026). NRSC_510_IPV_BI [Dataverse collection]. Borealis.
  https://demo.borealisdata.ca/dataverse/courtmccabe

  McCabe, C. (2026). Identifying Biomarkers and Neurocognitive Function to
  Improve Diagnostic Accuracy for Brain Injury in Survivors of Intimate
  Partner Violence [Source code]. GitHub.
  https://github.com/court-mccabe/NRSC_510

================================================================================
11. REFERENCES
================================================================================
Sources of the simulation parameters (also recorded in the Parameters_Sources
sheet of IPV_cohort_simulated_v7.xlsx):

  Advocates, Academics, Survivors and Clinicians to END Intimate Partner
      Violence (ASCEND-IPV) initiative: a prospective observational
      case-control study protocol to identify plasma biomarkers of intimate
      partner violence (IPV)-caused brain injury (BI). (2025). BMJ Open.
      https://doi.org/10.1136/bmjopen-2024-098025
  Makovec Knight, J., Hannon, O., Spitz, G., et al. (2025). Brain injury
      within intimate partner violence: what are the cognitive effects?
      Journal of Neurotrauma. https://doi.org/10.1177/08977151251388070
  Cimino, A. N., et al. (2019). The effect of intimate partner violence and
      probable traumatic brain injury on mental health outcomes for Black
      women. Journal of Aggression, Maltreatment & Trauma, 28(6), 714-731.
      https://doi.org/10.1080/10926771.2019.1587657
  Herbenick, D., et al. (2025). Prevalence and correlates of sexual choking
      and consensual non-consent (CNC) among college students: findings from
      a campus-representative survey. Journal of Sex & Marital Therapy,
      51(2), 224-242. https://doi.org/10.1080/0092623X.2025.2458173
  Mehr, J. B., et al. (2023). Intimate partner violence, substance use, and
      health comorbidities among women: a narrative review. Frontiers in
      Psychology, 13, 1028375. https://doi.org/10.3389/fpsyg.2022.1028375
  Esopenko, C., et al. (2024). IPV-related brain injury: unmasking and
      addressing the gaps. Journal of Neurotrauma, 41(19-20), 2219-2237.

Assay and panel documentation:

  Feng, W., Beer, J. C., Hao, Q., et al. (2023). NULISA: a proteomic liquid
      biopsy platform with attomolar sensitivity and high multiplexing.
      Nature Communications, 14, 7238.
      https://doi.org/10.1038/s41467-023-42834-x
  Alamar Biosciences. NULISAseq Neuro 220 panel.
      https://alamarbio.com/products-and-services/nulisaseq-neuro-220-panel/
  Alamar Biosciences. NULISAseqR User Guide, Chapter 2 (quality control).
      https://nulisaseqr.alamarbio.com/user-guide/quality-control.html

Statistical methods:

  Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate:
      a practical and powerful approach to multiple testing. Journal of the
      Royal Statistical Society B, 57(1), 289-300.
  Cohen, J. (1988). Statistical Power Analysis for the Behavioral Sciences
      (2nd ed.). Lawrence Erlbaum Associates.
  Ferreira, J. C., & Castro, A. (2022). Linear and logistic regression
      models: when to use and how to interpret them. Jornal Brasileiro de
      Pneumologia. PMC9747134.
  Ritchie, M. E., et al. (2015). limma powers differential expression
      analyses for RNA-sequencing and microarray studies. Nucleic Acids
      Research, 43(7), e47.

Software (versions used to run the scripts):

  R Core Team. R: A language and environment for statistical computing,
      version 4.6.1 (2026-06-24, ucrt build). R Foundation for Statistical
      Computing. https://www.r-project.org/
  Posit Software, PBC. RStudio, version 2026.8.2.200.
      https://posit.co/products/open-source/rstudio/
  Wickham, H., et al. (2019). Welcome to the tidyverse. Journal of Open
      Source Software, 4(43), 1686. https://doi.org/10.21105/joss.01686

  R packages (name, version, link):
    tidyverse     2.0.0    https://www.tidyverse.org/
    dplyr         1.2.1    https://dplyr.tidyverse.org/
    tidyr         1.3.2    https://tidyr.tidyverse.org/
    readr         2.2.0    https://readr.tidyverse.org/
    purrr         1.2.2    https://purrr.tidyverse.org/
    stringr       1.6.0    https://stringr.tidyverse.org/
    tibble        3.3.1    https://tibble.tidyverse.org/
    forcats       1.0.1    https://forcats.tidyverse.org/
    lubridate     1.9.5    https://lubridate.tidyverse.org/
    ggplot2       4.0.3    https://ggplot2.tidyverse.org/
    readxl        1.6.0    https://readxl.tidyverse.org/
    gtsummary     2.6.1    https://www.danieldsjoberg.com/gtsummary/
    naniar        1.1.0    https://naniar.njtierney.com/
    huxtable      6.0.2    https://hughjonesd.github.io/huxtable/
    openxlsx      4.2.9    https://ycphs.github.io/openxlsx/
    gt            1.3.0    https://gt.rstudio.com/
    emmeans       2.0.4    https://rvlenth.github.io/emmeans/
    MASS          7.3-65   https://cran.r-project.org/package=MASS
    broom         1.0.13   https://broom.tidymodels.org/
    ggpubr        1.0.0    https://rpkgs.datanovia.com/ggpubr/
    limma         3.68.5   https://bioconductor.org/packages/limma/
    pheatmap      1.0.13   https://cran.r-project.org/package=pheatmap
    ggrepel       0.9.8    https://ggrepel.slowkow.com/
    RColorBrewer  1.1-3    https://cran.r-project.org/package=RColorBrewer

Datasets in this Dataverse (citations as shown on each Borealis page):

  McCabe, Courtney, 2026, "Project Proposal: Identifying Biomarkers and
      Neurocognitive Function to Improve Diagnostic Accuracy for Brain Injury
      in Survivors of Intimate Partner Violence",
      https://doi.org/10.80240/FK2/9PZQJG, Borealis, V1
  McCabe, Courtney, 2026, "Update_Presentation_1",
      https://doi.org/10.80240/FK2/YFELMR, Borealis, V1
  McCabe, Courtney, 2026, "Final_Presentation",
      https://doi.org/10.80240/FK2/8GWOV4, Borealis, V1
  McCabe, Courtney, 2026, "IPB_simulated_data_v7",
      https://doi.org/10.80240/FK2/BEBFMO, Borealis, V1
  McCabe, Courtney, 2026, "IPV_RDS_clean",
      https://doi.org/10.80240/FK2/H0ZCFZ, Borealis, V2
  McCabe, Courtney, 2026, "intake_summary_tables",
      https://doi.org/10.80240/FK2/8HB7ZD, Borealis, V1
  McCabe, Courtney, 2026, "demographic_clinical_comparisons",
      https://doi.org/10.80240/FK2/VKZ5TA, Borealis, V2
  McCabe, Courtney, 2026, "xlsx_export_data",
      https://doi.org/10.80240/FK2/2OABNQ, Borealis, V1,
      UNF:6:YfawbKcjRmm2RE7QsKhyTw== [fileUNF]
  McCabe, Courtney, 2026, "Heatmap_Volcano_Cog_Data",
      https://doi.org/10.80240/FK2/5MGE1T, Borealis, V1
  McCabe, Courtney, 2026, "GITHUB_readme",
      https://doi.org/10.80240/FK2/C77IAZ, Borealis, latest version
  McCabe, Courtney, 2026, "README_dataverse",
      https://doi.org/10.80240/FK2/Z6N5RR, Borealis, latest version

================================================================================
12. ACKNOWLEDGMENTS AND CONTACT
================================================================================
Thank you to the Wellington Lab for guidance and support throughout this
project, and to the NRSC 510 instructors Dr. Timothy Murphy and Jeff LeDue, the
guest lecturers, and the peer support tutor, Margo, for helping me learn coding
skills and troubleshoot throughout the course.

Questions about this Dataverse: use the Contact button on the Dataverse page
(https://demo.borealisdata.ca/dataverse/courtmccabe).

================================================================================
END OF README
================================================================================
