library(flextable)
library(dplyr)

# RDM experiments from the Confidence Database
rdm_table <- data.frame(
  Dataset = c(
    "Desender_2021_Cognit",
    "Desender_2022_Exp1",
    "Desender_2022_Exp1S",
    "Gherman_2018",
    "Hellmann_2023_Exp2",
    "Konishi_2019",
    "Kvam_2015_ch",
    "Kvam_2015_nc",
    "Lempert_2015",
    "Sherman_unpub_Expt2",
    "VanBoxtel_2019_Expt1",
    "VanBoxtel_2019_Expt2",
    "Yeon_unpub_Exp1",
    "Yeon_unpub_Exp2",
    "Gallagher_2019_Exp1",
    "Gallagher_2019_Exp2",
    "Law_unpub",
    "OHora_2017",
    "OHora_unpub_1",
    "OHora_unpub_2",
    "Rausch_2014",
    "Zylberberg_2016"
  ),
  Manipulation = c(
    "Response mode (simultaneous vs sequential) & motion volatility",
    "Speed vs. Accuracy instruction",
    "Speed vs. Accuracy instruction",
    "None (threshold-based difficulty)",
    "Motion coherence only",
    "Dual-task (motion+color), stimulus duration, staircase vs constant",
    "Coherence + confidence prompt timing (5/750/1500 ms)",
    "Coherence + confidence prompt timing (5/750/1500 ms)",
    "None (staircase, auditory task)",
    "Expected difficulty (block-wise: 75/50/25% easy trials)",
    "Dot noise level + double-pass paradigm",
    "Dot noise level + double-pass paradigm",
    "Motion volatility (interleaved)",
    "Motion volatility (blocked)",
    "Motion adaptation direction (left/right/none)",
    "Adaptation (noise) + default-direction cue",
    "Coherence only (staircase-calibrated)",
    "None (mouse/eye movement study)",
    "Motivation (lottery incentive halfway through)",
    "Bidirectional wager design",
    "Scale type (discrete 4-point vs continuous VAS)",
    "Motion volatility"
  ),
  N_coherence_levels = c(
    "4 (.05, .1, .2, .4)",
    "1 (fixed .2)",
    "1 (fixed .2)",
    "Not specified (threshold)",
    "5",
    "Variable (staircase or constant)",
    "4 (2/4/8/16%)",
    "4 (2/4/8/16%)",
    "Staircase (continuous)",
    "2 (staircase-calibrated: ~80% / ~60%)",
    "8 (Gaussian SD: 0–100°)",
    "8 (Gaussian SD: 0–51°)",
    "1 (staircase threshold)",
    "1 (staircase threshold)",
    "11 (0–30%)",
    "11 (0–30%)",
    "5 (staircase-calibrated)",
    "4 (.032, .064, .128, .256)",
    "4 (.032, .064, .128, .256)",
    "4 (.032, .064, .128, .256)",
    "6 (.016–.5)",
    "6"
  ),
  Simultaneous = c(
    "Yes (condition i) + sequential versions",
    "No",
    "No",
    "No",
    "Yes",
    "No",
    "No",
    "Yes",
    "No",
    "No",
    "Yes",
    "Yes",
    "No",
    "No",
    "No (sequential, binary)",
    "No (sequential, binary)",
    "Yes",
    "No (post-decision wager)",
    "No (post-decision wager)",
    "No (post-decision wager)",
    "No",
    "No"
  ),
  Confidence_scale = c(
    "6-point (sure left → sure right or certainly wrong → certainly correct)",
    "6-point (certainly wrong → certainly correct)",
    "Continuous (certainly wrong → certainly correct)",
    "Discrete 9-point (1=guess, 9=certain)",
    "Continuous VAS (−1 unsure to +1 sure)",
    "50–100 (guess–certain)",
    "Continuous 0–100",
    "Continuous 0–100",
    "1–6 continuous",
    "50–100",
    "4-point per direction (confidence wheel)",
    "4-point per direction (confidence wheel)",
    "4-point",
    "4-point",
    "Binary (high/low)",
    "Binary (high/low)",
    "4-point (1=lowest, 4=highest)",
    "Wager 10–50 (unidirectional)",
    "Wager 10–50 (unidirectional)",
    "Wager 10–50 (bidirectional, signed)",
    "0–3 (discrete or continuous)",
    "Continuous 0–1"
  ),
  Notes = c(
    "3 conditions: simultaneous, sequential, sequential+continued motion",
    "Online (COVID); binary left/right response",
    "Online (COVID); supplementary replication",
    "fMRI; ~40 min threshold training per subject",
    "Joystick response; up/down direction",
    "4 sub-experiments; motion+color dual-task",
    "Choice dataset; radial mouse scale; confidence can be revised",
    "No-choice dataset; confidence more extreme than _ch",
    "AUDITORY task (click trains), not visual RDM",
    "RTs for confidence not collected",
    "Large angle (+/−22°); AQ scores available",
    "Small angle (+/−5°); AQ scores available",
    "Volatility = coherent dots briefly reverse direction",
    "Same as Exp1 but blocked design",
    "No RT recorded; motion aftereffect study",
    "No RT recorded; attractive vs contrastive aftereffect",
    "Keyboard: [z,x,c,v]=left; [m,,./]=right",
    "Wager = confidence proxy; mouse tracking",
    "Mouse tracking; timeout + motivation manipulation",
    "Can bet against own response",
    "360 possible motion directions; visibility rating",
    "Fixed 200ms stimulus; many sessions"
  ),
  stringsAsFactors = FALSE
)

# Mark auditory experiment
rdm_table$Dataset[rdm_table$Dataset == "Lempert_2015"] <- "Lempert_2015 *"

ft <- flextable(rdm_table) |>
  set_header_labels(
    Dataset             = "Dataset",
    Manipulation        = "Manipulation",
    N_coherence_levels  = "# Coherence levels",
    Simultaneous        = "Simultaneous conf+response",
    Confidence_scale    = "Confidence scale",
    Notes               = "Notes"
  ) |>
  # Highlight simultaneous datasets
  bg(
    i = ~ Simultaneous %in% c("Yes", "Yes (condition i) + sequential versions"),
    bg = "#d4edda"
  ) |>
  # Highlight auditory outlier
  bg(
    i = ~ grepl("\\*", Dataset),
    bg = "#fff3cd"
  ) |>
  bold(part = "header") |>
  fontsize(size = 9, part = "all") |>
  font(fontname = "Arial", part = "all") |>
  set_table_properties(layout = "autofit") |>
  width(j = "Dataset",            width = 1.5) |>
  width(j = "Manipulation",       width = 2.5) |>
  width(j = "N_coherence_levels", width = 1.6) |>
  width(j = "Simultaneous",       width = 1.8) |>
  width(j = "Confidence_scale",   width = 2.0) |>
  width(j = "Notes",              width = 2.2) |>
  align(j = "Simultaneous", align = "center", part = "all") |>
  add_footer_lines("Green rows = simultaneous confidence + response. * Lempert_2015 is auditory (click trains), not visual RDM.") |>
  fontsize(size = 8, part = "footer") |>
  color(color = "gray40", part = "footer")

# Print to viewer
ft

# Save as Word document
save_as_docx(ft, path = "RDM_database_table.docx")
message("Table saved to RDM_database_table.docx")
