library(shiny)

source("utility.R")
ui <- fluidPage(
  sidebarLayout(
    
    sidebarPanel(
      width = 3,
      
      sliderInput(
        "crition",
        "Threshold",
        min = -20,
        max = 10,
        value = -5,
        step = 0.1
      ),
      
      sliderInput(
        "sigmae_log",
        "Sensory noise (sigma)",
        min = -1,
        max = 4,
        value = 0.5,
        step = 0.1
      ),
      
      sliderInput(
        "lapse_logit",
        "Lapse (logit scale)",
        min = -6,
        max = -2,
        value = -4,
        step = 0.1
      ),
      
      sliderInput(
        "sigmam_log",
        "Metacognitive noise",
        min = -2,
        max = 4,
        value = 1,
        step = 0.1
      ),
      
      sliderInput(
        "confprec_log",
        "Confidence precision",
        min = -2,
        max = 6,
        value = 2,
        step = 0.1
      ),
      
      sliderInput(
        "c0",
        "Lower cutpoint",
        min = -5,
        max = 0,
        value = -2.5,
        step = 0.1
      ),
      
      sliderInput(
        "c1",
        "Upper cutpoint",
        min = 0,
        max = 5,
        value = 2.5,
        step = 0.1
      ),
      
      sliderInput(
        "n_trials",
        "Number of trials",
        min = 10,
        max = 150,
        value = 75,
        step = 1
      ),
      
      checkboxInput(
        "use_seed",
        "Use seed",
        value = FALSE
      ),
      
      conditionalPanel(
        condition = "input.use_seed == true",
        
        numericInput(
          "seed",
          "Seed",
          value = 1997,
          min = 0,
          step = 1
        )
      ),
      
      actionButton(
        "simulate",
        "Simulate"
      )
    ),
    
    mainPanel(
      width = 9,
      plotOutput(
        "jointPlot",
        width = "100%",
        height = "500px"
      )
    )
  )
)

server <- function(input, output, session) {
  
  sim <- eventReactive(input$simulate, {
    
    simulate_joint_agents(
      n_trials = input$n_trials,
      crition = input$crition,
      sigmae_log = input$sigmae_log,
      lapse_logit = input$lapse_logit,
      sigmam_log = input$sigmam_log,
      confprec_log = input$confprec_log,
      c0 = input$c0,
      c1 = input$c1,
      seed = if (input$use_seed) {
        input$seed
      } else {
        NULL
      }
    )
    
  })
  
  output$jointPlot <- renderPlot({
    
    req(sim())
    
    plot_joint(sim())
    
  })
}

shinyApp(ui, server)