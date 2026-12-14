# Data loading and exclusions for the publication analyses.
# Requires tidyverse.

load_data = function(data_dir = here::here("Sequential sampling","Data"), trialtypes = "Main"){
  
  # Returns ALL main-task trials (confidence blocks and the visibility/"control" block),
  # including trials without a decision or without a rating. Exclusions are applied in
  # prepare_model_data(), so that no-response rates are computed on the full set of trials.
  #
  # Coding of missing responses in the task (RDM_mrr.py):
  #  - no decision within 2 s: resp = "[]", scale = None, cor = 0, SR_conf = None, interval = None,
  #    and RTdec is NOT reset, i.e. it holds the RT of the previous trial.
  #  - no rating within 3 s: SR_conf = None (scale is still recorded).
  #  - key press registered in the last frame of the 2 s window: the task checks for a key
  #    before checking the time, so the response is kept, but the time-out branch also runs
  #    ("No response, try to be faster next trial!" for 1 s) before the RT is taken. These
  #    trials have RT of about 3.02 s and were shown to the participant as misses, so they are
  #    treated as no-decision trials here (17 trials in the included sample).

  files = list.files(data_dir, recursive = T, full.names = T)
  paths = files[grepl("\\d\\.csv$", files)]
  
  df = data.frame()
  for(path in paths){
    print(path)
    subjectID = basename(path)
    
    dd = read.csv(path, na.strings = c("None", "NA", "")) %>% mutate(X = NULL) %>% 
      filter(Trialtype %in% trialtypes) %>% 
      mutate(ID = subjectID,
             # 2.5 s separates the late key presses (about 3.02 s, see above) from valid RTs (< 2 s)
             no_decision = !(resp %in% c("up", "down")) | coalesce(as.numeric(RTdec) > 2.5, FALSE),
             resp = case_when(resp == "down" ~ 0, resp == "up" ~ 1, TRUE ~ NA_real_),
             RTdec = ifelse(no_decision, NA, as.numeric(RTdec)),
             cor = ifelse(no_decision, NA, cor),
             SR_conf = as.numeric(SR_conf),
             interval = as.numeric(interval),
             D = ifelse(dots.direction == 270,-1,1),
             stim = ifelse(dots.direction == 270, -coherence,coherence)) %>%
      mutate(ACC = case_when(no_decision ~ NA_real_,
                             resp == 1 & stim > 0 ~ 1,
                             resp == 0 & stim < 0 ~ 1,
                             TRUE ~ 0))
    
    # no-decision trials have no scale recorded; take it from the other trials in the same block
    if ("block" %in% names(dd)) {
      dd = dd %>% group_by(Trialtype, block) %>% 
        mutate(scale = ifelse(is.na(scale) & Trialtype == "Main", dplyr::first(na.omit(scale)), scale)) %>% 
        ungroup()
    } else {
      dd$block = NA
    }
    
    if ("sub" %in% names(dd)) {
      names(dd)[names(dd) == "sub"] = "subject"
    }
    
    dd = dd %>%
      rename(X = stim, RT = RTdec, Correct = cor, Y = resp, Confidence = SR_conf) %>% 
      mutate(subject = as.numeric(sub(".*sub(\\d{3})\\.csv$", "\\1", path)),
             no_rating = !no_decision & is.na(Confidence),
             RTrating = as.numeric(RTrating),
             # actual time between the response and the rating scale: the task waits
             # interval - RT - 0.05 s, sends a 50 ms trigger pulse, then shows the scale
             # (RDM_mrr.py:1181-1183), i.e. `interval` is timed from the start of the trial
             conf_wait = interval - RT) %>%
      select(X,Correct,Y,RT,Confidence,scale,D, coherence,Trialtype,ACC,RTrating,
             interval,conf_wait,interTrial.interval,block,any_of("dotlife"),
             subject,age,gender,ID,no_decision,no_rating) %>%
      as.data.frame()
    
    df = rbind(df,dd)
  }
  
  return(df)
  
}


prepare_model_data = function(df,
                              acc_cut = 0.60,
                              noresp_cut = 0.30,
                              min_rt = 0.150,
                              exclusion_scales = c("conf", "control")){
  
  # Applies the trial- and participant-level exclusions and returns the data for the
  # confidence model.
  #
  # Preregistered criteria (computed over all main-task trials, i.e. `exclusion_scales`):
  #  - trials with RT < min_rt are no-response trials and are removed from the analysis
  #  - participants with a no-response rate (no decision, no rating, or RT < min_rt) > noresp_cut are excluded
  #  - participants with accuracy < acc_cut (on trials with a valid decision) are excluded
  #
  # Additional trial removals (deviations, reported in the pre-registration updates / paper):
  #  - sub001 and sub010: high-coherence trials removed. The dotlife staircase was run at
  #    coherence 0.9 instead of 0.3 (overwritten variable), giving very low dotlife values that
  #    together with high coherence produced a reverse-phi-like illusion (guessing-like
  #    performance at the highest coherences).
  #  - sub030: the participant had to leave before the final block; the experimenter clicked
  #    through that block to end the session, so its responses are not the participant's.
  #    The block is treated as not administered (it does not count towards the no-response rate).
  
  coherence_cut = c("RDM_reportz_sub001.csv" = 0.6,
                    "RDM_reportz_sub010.csv" = 0.4)
  incomplete_last_block = c("RDM_reportz_sub030.csv")
  
  df = df %>% 
    filter(Trialtype == "Main") %>% 
    mutate(subject = as.numeric(as.factor(subject))) %>% 
    filter(is.na(unname(coherence_cut[ID])) | abs(X) < unname(coherence_cut[ID]))
  
  last_block = max(df$block, na.rm = TRUE)
  in_last_block = df$ID %in% incomplete_last_block & df$block %in% last_block
  message("Removing ", sum(in_last_block), " trials from the final block (block ", last_block, ") of: ",
          paste(incomplete_last_block, collapse = ", "))
  df = df[!in_last_block, ]
  
  df = df %>% 
    mutate(fast_rt = !no_decision & RT < min_rt,
           no_response = no_decision | no_rating | fast_rt)
  
  exclusions = df %>% 
    filter(is.na(scale) | scale %in% exclusion_scales) %>% 
    group_by(ID) %>% 
    summarize(n_trials = n(),
              n_no_decision = sum(no_decision),
              n_no_rating = sum(no_rating),
              n_fast_rt = sum(fast_rt),
              noresp_rate = mean(no_response),
              accuracy = mean(Correct[!no_decision & !fast_rt]),
              .groups = "drop") %>% 
    mutate(excl_accuracy = coalesce(accuracy < acc_cut, TRUE),
           excl_noresp = noresp_rate > noresp_cut,
           excluded = excl_accuracy | excl_noresp)
  
  dd = df %>% 
    filter(ID %in% exclusions$ID[!exclusions$excluded]) %>% 
    filter(scale == "conf", !no_response) %>% 
    drop_na(X, Y, Correct, RT, Confidence, interval, D)
  
  return(list(data = dd,
              trials = df,   # all main-task trials after the trial-level removals (before participant exclusion)
              exclusions = exclusions,
              n_excluded_correctness = sum(exclusions$excl_accuracy),
              n_excluded_trials = sum(exclusions$excl_noresp),
              n_excluded = sum(exclusions$excluded)))
}
