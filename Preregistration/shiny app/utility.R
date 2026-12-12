

pacman::p_load(tidyverse,shiny)

choice_lapse <- function(stim,sigma_e,threshold,lapse){
  lapse*0.5 + (1-lapse) * pnorm((stim - threshold) / (sigma_e))
}

confidence_pos <- function(stim,sigma_e,sigma_m,beta){
  
  z <- (stim - beta) / sqrt(sigma_e^2 )
  mu_cond <- (stim - beta) + (sigma_e^2 / (sqrt(sigma_e^2 ))) * dnorm(z) / pnorm(z)
  
  pnorm(mu_cond / (sqrt(sigma_m^2 )))
  
}

confidence_neg <- function(stim,sigma_e,sigma_m,beta){
  z <- (stim - beta) / sqrt(sigma_e^2 )
  mu_cond <- (stim - beta) - (sigma_e^2 / (sqrt(sigma_e^2 ))) * dnorm(-z) / pnorm(-z)
  1 - pnorm(mu_cond / (sqrt(sigma_m^2 )))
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
    lapse_logit = -3,
    sigmam_log = 1,
    confprec_log = 2,
    c0 = -3,
    c1 = 3,
    seed = 1997){
  
  if (!is.null(seed))
    set.seed(seed)
  
  stimulus = rnorm(n_trials, crition, exp(sigmae_log))
  
  
  df_detect_warm =
    data.frame(stimulus = stimulus) %>%
    mutate(choice = choice_lapse(stimulus, 
                                 exp(sigmae_log),
                                 crition,
                                 plogis(lapse_logit))
    ) %>%
    rowwise() %>%
    mutate(
      response = rbinom(1,1,choice),
      alpha = crition,
      sigmae = exp(sigmae_log),
      lapse = plogis(lapse_logit),
      confprec = exp(confprec_log),
      sigmam = exp(sigmam_log),
      c0 = c0, 
      c1 = c1
    ) %>%
    mutate(
      confidence = ifelse(
        response == 1,
        (1-lapse)*(confidence_pos(stimulus,sigmae,sigmam,alpha)*2-1),
        (1-lapse)*(confidence_neg(stimulus,sigmae,sigmam,alpha)*2-1)
      )
    ) %>%
    ungroup() %>% 
    rowwise() %>% mutate(confidence_resp = rordbeta(1,confidence,confprec,cutpoints = c(c0, c1)))
  
  
  return(detect = df_detect_warm)
  
}


plot_joint = function(df){
  df %>% mutate(response_num = response,
                Response = as.factor(response_num)) %>% 
    ggplot()+
    geom_point(aes(x = stimulus, y = response_num,col = "Binary responses"), alpha = .3, position = position_jitter(height = 0.02))+
    geom_line(aes(x = stimulus, y = choice, col = "Binary responses"),linewidth = 1.2)+
    geom_point(aes(x = stimulus, y = confidence_resp, col = paste0("Confidence \nResponse ", Response)), alpha = .3)+
    geom_smooth(aes(x = stimulus, y = confidence, col = paste0("Confidence \nResponse ", Response)),linewidth = 1.2)+
    theme_minimal(base_size = 14)+  
    theme(legend.position = "top",
          legend.title = element_blank())+
    # scale_x_continuous(limits = c(-20, 10))+
    scale_fill_manual(values = c("black","orange","green4"))+
    scale_color_manual(values = c("black","orange","green4"))+
    ylab("P('Detect') / Confidence")+
    xlab("Stimulus intensity")
  
}