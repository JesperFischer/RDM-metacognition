choice_lapse <- function(stim,sigma_e,sigma_c,threshold,lapse){
  lapse*0.5 + (1-lapse) * pnorm((stim - threshold) / sqrt(sigma_e^2 + sigma_c^2))
}

choice_nolapse <- function(stim,sigma_e,sigma_c,threshold){
  pnorm((stim - threshold) / sqrt(sigma_e^2 + sigma_c^2))
}

confidence_pos <- function(stim,sigma_e,sigma_c,sigma_m,beta){
  
  z <- (stim - beta) / sqrt(sigma_e^2 + sigma_c^2)
  mu_cond <- (stim - beta) + (sigma_e^2 / (sqrt(sigma_e^2 + sigma_c^2))) * dnorm(z) / pnorm(z)
  
  pnorm(mu_cond / (sqrt(sigma_m^2 + sigma_c^2)))
  
}

confidence_neg <- function(stim,sigma_e,sigma_c,sigma_m,beta){
  z <- (stim - beta) / sqrt(sigma_e^2 + sigma_c^2)
  mu_cond <- (stim - beta) - (sigma_e^2 / (sqrt(sigma_e^2 + sigma_c^2))) * dnorm(-z) / pnorm(-z)
  1 - pnorm(mu_cond / (sqrt(sigma_m^2 + sigma_c^2)))
}


induced_dirichlet_rng <- function(phi) {
  # Draw from a symmetric Dirichlet(alpha = 1)
  p <- as.numeric(gtools::rdirichlet(1, c(5,20,5)))
  c <- numeric(2)
  c[1] <- phi - qlogis(1 - p[1])
  c[2] <- phi - qlogis(plogis(phi - c[1]) - p[2])
  c
}

rordbeta <- function(n=100,
                     mu=0.5,
                     phi=1,
                     cutpoints=c(-1,1)) {
  
  if(!all(mu>0 & mu<1) ) {
    
    stop("Please pass a numeric value for mu that is between 0 and 1.")
    
  }
  
  if(!all(phi>0)) {
    
    stop("Please pass a numeric value for phi that is greater than 0.")
    
  }
  
  if(!(length(mu) %in% c(1,n))) {
    
    stop("Please pass a vector for mu that is either length 1 or length N.")
    
  }
  
  if(!(length(phi) %in% c(1,n))) {
    
    stop("Please pass a vector for phi that is either length 1 or length N.")
    
  }
  
  mu_ql <- qlogis(mu)
  
  if(length(mu_ql)==1) {
    mu_ql <- rep(mu_ql, n)
  }
  
  # CRITICAL ALIGNMENT: Match Stan's internal thresh transformation
  thresh_1 <- cutpoints[1]
  thresh_2 <- cutpoints[2]
  
  # Calculate probabilities based on the Stan-aligned thresholds
  low <- 1 - plogis(mu_ql - thresh_1)
  middle <- plogis(mu_ql - thresh_1) - plogis(mu_ql - thresh_2)
  high <- plogis(mu_ql - thresh_2)
  
  # we'll assume the same eta was used to generate outcomes
  
  out_beta <- rbeta(n = n,mu * phi, (1 - mu) * phi)
  
  # now determine which one we get for each observation
  outcomes <- sapply(1:n, function(i) {
    
    sample(1:3,size=1,prob=c(low[i],middle[i],high[i]))
    
  })
  
  # if we get underflow/overflow, assign the max/min based on double floating point precision
  
  out_beta[out_beta==1] <- out_beta[out_beta==1] - .Machine$double.eps
  out_beta[out_beta==0] <- out_beta[out_beta==0] + .Machine$double.eps
  
  # now combine binary (0/1) with proportion (beta)
  
  final_out <- sapply(1:n,function(i) {
    if(outcomes[i]==1) {
      return(0)
    } else if(outcomes[i]==2) {
      return(out_beta[i])
    } else {
      return(1)
    }
  })
  
  
  return(final_out)
  
}





simulate_joint_agents <- function(
    n_trials = 100,
    crition = 0,
    sigmae_log = 0.5,
    sigmac_log = 0,
    lapse_logit = NA,
    sigmam_log = 1,
    confprec_log = NA,
    seed = 1997){
  
  if (!is.null(seed))
    set.seed(seed)
  
  cuts = induced_dirichlet_rng(0)
  warm_c0 = cuts[1]
  warm_c1 = cuts[2]
  
  stimulus_warm = rnorm(n_trials, crition, sqrt(exp(sigmae_log)^2 + exp(sigmac_log)^2))
  
  if(is.na(lapse_logit)){
    df_detect_warm =
      data.frame(stimulus = stimulus_warm) %>%
      mutate(choice = choice_nolapse(stimulus, 
                                     exp(sigmae_log),
                                     exp(sigmac_log),
                                     crition)
      ) %>%
      rowwise() %>%
      mutate(
        response = rbinom(1,1,choice),
        alpha = crition,
        sigmae = exp(sigmae_log),
        sigmac = exp(sigmac_log),
        lapse = plogis(lapse_logit),
        confprec = exp(confprec_log),
        sigmam = exp(sigmam_log),
        c0 = warm_c0, 
        c1 = warm_c1
      ) %>%
      mutate(
        confidence = ifelse(
          response == 1,
          # (1-lapse)*(confidence_pos(stimulus,sigma,sigmac,sigmam,alpha)*2-1),
          # (1-lapse)*(confidence_neg(stimulus,sigma,sigmac,sigmam,alpha)*2-1)
          (confidence_pos(stimulus,sigmae,sigmac,sigmam,alpha)),
          (confidence_neg(stimulus,sigmae,sigmac,sigmam,alpha))
        )
      ) %>%
      ungroup()
    return(detect = df_detect_warm)
  }
  
  if(!is.na(lapse_logit) & is.na(confprec_log)){
    df_detect_warm =
      data.frame(stimulus = stimulus_warm) %>%
      mutate(choice = choice_lapse(stimulus, 
                                   exp(sigmae_log),
                                   exp(sigmac_log),
                                   crition,
                                   plogis(lapse_logit))
      ) %>%
      rowwise() %>%
      mutate(
        response = rbinom(1,1,choice),
        alpha = crition,
        sigmae = exp(sigmae_log),
        sigmac = exp(sigmac_log),
        lapse = plogis(lapse_logit),
        confprec = exp(confprec_log),
        sigmam = exp(sigmam_log),
        c0 = warm_c0, 
        c1 = warm_c1
      ) %>%
      mutate(
        confidence = ifelse(
          response == 1,
          # (1-lapse)*(confidence_pos(stimulus,sigma,sigmac,sigmam,alpha)*2-1),
          # (1-lapse)*(confidence_neg(stimulus,sigma,sigmac,sigmam,alpha)*2-1)
          (confidence_pos(stimulus,sigmae,sigmac,sigmam,alpha)),
          (confidence_neg(stimulus,sigmae,sigmac,sigmam,alpha))
        )
      ) %>%
      ungroup()
    return(detect = df_detect_warm)
  }
  
  
  if(!is.na(lapse_logit) & !is.na(confprec_log)){
    df_detect_warm =
      data.frame(stimulus = stimulus_warm) %>%
      mutate(choice = choice_lapse(stimulus, 
                                   exp(sigmae_log),
                                   exp(sigmac_log),
                                   crition,
                                   plogis(lapse_logit))
      ) %>%
      rowwise() %>%
      mutate(
        response = rbinom(1,1,choice),
        alpha = crition,
        sigmae = exp(sigmae_log),
        sigmac = exp(sigmac_log),
        lapse = plogis(lapse_logit),
        confprec = exp(confprec_log),
        sigmam = exp(sigmam_log),
        c0 = warm_c0, 
        c1 = warm_c1
      ) %>%
      mutate(
        confidence = ifelse(
          response == 1,
          (1-lapse)*(confidence_pos(stimulus,sigma,sigmac,sigmam,alpha)*2-1),
          (1-lapse)*(confidence_neg(stimulus,sigma,sigmac,sigmam,alpha)*2-1)
        )
      ) %>%
      ungroup()
    return(detect = df_detect_warm)
  }
  
  
  
  # df_detect_warm <- df_detect_warm %>% rowwise() %>% mutate(confidence_resp = rordbeta(1,confidence,confprec,cutpoints = c(warm_c0, warm_c1)))
  
  
  return(detect = df_detect_warm)
  
}













plot_joint = function(df){
  df %>% mutate(response_num = response,
                Response = as.factor(response_num)) %>% 
    ggplot()+
    # geom_point(aes(x = stimulus, y = response_num), col = "black", alpha = .3)+
    geom_line(aes(x = stimulus, y = choice, col = task), col = "black",linewidth = 1.2)+
    # geom_point(aes(x = stimulus, y = confidence_resp, col = Response), alpha = .3, position = position_jitter(height = 0.02))+
    geom_line(aes(x = stimulus, y = confidence, col = Response),linewidth = 1.2)+
    theme_minimal(base_size = 14)+
    theme(legend.position = "top")+
    scale_color_manual(values =c("orange","green4"))+
    ylab("P('Detect') / Confidence")+
    xlab("Stimulus intensity")
  
}

