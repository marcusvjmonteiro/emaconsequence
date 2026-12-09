# emaconsequence planner: layers 1, 2 and 2b in a browser. Layer 3 (Stan) is not run from the app.
library(shiny)
library(emaconsequence)

ui <- fluidPage(
  titlePanel("emaconsequence: compare EMA prompt schedules"),
  sidebarLayout(
    sidebarPanel(width = 4,
      h4("What you expect"),
      sliderInput("p0", "Chance of the target behaviour, no recent consequence (p0)", 0.05, 0.9, 0.30, 0.01),
      sliderInput("p1", "Chance just after one consequence (p1), range", 0.05, 0.95, c(0.45, 0.65), 0.01),
      sliderInput("hl", "Half-life of the effect (hours), range", 0.25, 48, c(1, 6), 0.25),
      sliderInput("kappa", "Share of occurrences followed by the consequence (kappa)", 0.1, 1, 0.7, 0.05),
      h4("Study"),
      numericInput("days", "Days", 14, 1, 120),
      numericInput("ppd", "Scheduled prompts per day", 5, 1, 20),
      sliderInput("win", "Waking window (clock hours)", 0, 24, c(9, 21), 0.5),
      sliderInput("opp", "Opportunity (answered and in the situation)", 0.1, 1, 0.6, 0.05),
      sliderInput("popp", "Opportunity of event-triggered prompts", 0.1, 1, 0.6, 0.05),
      checkboxInput("night", "Effect keeps decaying overnight", TRUE),
      h4("Schedules to compare"),
      checkboxGroupInput("types", NULL, c("fixed", "stratified", "random", "jitter"), c("fixed", "stratified")),
      numericInput("probe", "Add a variant with an extra prompt this many minutes after each reported occurrence (0 = none)", 15, 0, 240),
      actionButton("go", "Compare", class = "btn-primary"),
      p(em("Numbers are analytic (expected information) except the days-for-reliability panel, which is an approximation."))
    ),
    mainPanel(width = 8,
      tabsetPanel(
        tabPanel("Design check", verbatimTextOutput("chk")),
        tabPanel("Comparison", verbatimTextOutput("cmp"), plotOutput("cmp_plot", height = 320)),
        tabPanel("Days for reliability", p("For the robust choice."), verbatimTextOutput("bud"), plotOutput("bud_plot", height = 320)),
        tabPanel("Table", tableOutput("tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  res <- eventReactive(input$go, {
    validate(need(length(input$types) > 0 || input$probe > 0, "Choose at least one schedule."))
    p <- m3_elicit(input$p0, input$p1, input$hl, input$kappa)
    mk <- function(ty, probe = NULL) ema_schedule(input$days, input$ppd, window = input$win, type = ty,
                                                  probe_lag = probe, night_decay = input$night, opportunity = input$opp,
                                                  probe_opportunity = input$popp)
    s <- setNames(lapply(input$types, mk), input$types)
    if (input$probe > 0) s[[sprintf("stratified+probe%dmin", input$probe)]] <- mk("stratified", input$probe / 60)
    withProgress(message = "Computing", value = 0, {
      incProgress(0.1, detail = "design check")
      ck <- check_design(s, p, n_hist = 100)
      incProgress(0.4, detail = "comparison")
      cmp <- compare_schedules(s, p, n_hist = 200, n_boot = 100)
      incProgress(0.3, detail = "reliability")
      best <- s[[cmp$robust_choice]]
      bud <- prompts_needed(best, p, budgets = unique(round(input$days * c(0.5, 1, 2, 4))), n_persons = 150, grid_n = 2)
    })
    list(ck = ck, cmp = cmp, bud = bud)
  })
  output$cmp <- renderPrint(print(res()$cmp))
  output$cmp_plot <- renderPlot(plot(res()$cmp))
  output$chk <- renderPrint(print(res()$ck))
  output$bud <- renderPrint(print(res()$bud))
  output$bud_plot <- renderPlot(plot(res()$bud))
  output$tab <- renderTable(summary(res()$cmp)[, c("schedule", "point", "n_regular", "days_run", "matched",
                                                    "prompts", "se_alpha", "se_alpha_over_tau", "rel_se_alpha",
                                                    "rel_lo", "rel_hi", "se_logdelta", "cor_alpha_logdelta", "W", "CV",
                                                    "evidence", "extrapolation", "not_covered")], digits = 3)
}

shinyApp(ui, server)
