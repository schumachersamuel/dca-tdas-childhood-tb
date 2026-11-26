###############################################
## Decision Curve Analysis                   ##
## Paediatric TB Diagnostic Algorithms       ##
## shinyapps.io deployment copy              ##
###############################################

library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)

## ---- Algorithm definitions (same list as DCA_for_TDAs.R) ----

tests_tb <- list(
  "Marais criteria"           = list(sensitivity = 0.17, specificity = 0.88),
  "Stegen-Toledo (cutoff 5)"  = list(sensitivity = 0.52, specificity = 0.85),
  "Uganda NTLP"               = list(sensitivity = 0.67, specificity = 0.61),
  "Desk Guide"                = list(sensitivity = 0.76, specificity = 0.45),
  "Brazilian MoH (cutoff 30)" = list(sensitivity = 0.89, specificity = 0.34),
  "Keith Edward score"        = list(sensitivity = 0.91, specificity = 0.23),
  "Marcy algorithm"           = list(sensitivity = 0.83, specificity = 0.34),
  "Gunasekera algorithm"      = list(sensitivity = 0.93, specificity = 0.16),
  "Algorithm A"               = list(sensitivity = 0.86, specificity = 0.37),
  "Algorithm B"               = list(sensitivity = 0.84, specificity = 0.30)
)


## ---- Core functions (aligned with DCA_for_TDAs.R) ----

nb_from_metrics <- function(se, sp, prev, thresholds, model_name) {
  stopifnot(all(thresholds > 0 & thresholds < 1))
  TP_over_N <- se * prev
  FP_over_N <- (1 - sp) * (1 - prev)
  odds_t    <- thresholds / (1 - thresholds)
  NB        <- TP_over_N - FP_over_N * odds_t
  tibble(threshold = thresholds, net_benefit = NB, model = model_name)
}

nb_treat_all <- function(prev, thresholds) {
  odds_t <- thresholds / (1 - thresholds)
  NB     <- prev - (1 - prev) * odds_t
  tibble(threshold = thresholds, net_benefit = NB, model = "Treat all")
}

nb_treat_none <- function(thresholds) {
  tibble(threshold = thresholds, net_benefit = 0, model = "Treat none")
}

# Net interventions avoided per 100 vs treat-all
compute_net_reduction <- function(df_nb) {
  df_nb %>%
    group_by(threshold) %>%
    mutate(
      odds_t               = threshold / (1 - threshold),
      nb_treat_all_val     = net_benefit[model == "Treat all"],
      net_reduction_per_100 = ifelse(
        model %in% c("Treat all", "Treat none"), NA_real_,
        (net_benefit - nb_treat_all_val) / odds_t * 100
      )
    ) %>%
    ungroup()
}

# Harm trade-off: number willing to treat unnecessarily per 1 true case
pt_to_tradeoff <- function(pt) (1 - pt) / pt

# Validate a custom algorithm entry — returns TRUE if usable
custom_valid <- function(name, se, sp) {
  nchar(trimws(name)) > 0 &&
    !is.na(se) && se >= 0 && se <= 1 &&
    !is.na(sp) && sp >= 0 && sp <= 1
}


## ---- UI ----

ui <- fluidPage(

  titlePanel("Decision Curve Analysis — Paediatric TB Diagnostic Algorithms"),

  sidebarLayout(
    sidebarPanel(

      h4("Population"),
      sliderInput("prev", "Prevalence:",
                  min = 0.01, max = 0.50, value = 0.10, step = 0.01),

      hr(),
      h4("Pre-loaded algorithms"),
      checkboxGroupInput("selected_algorithms", NULL,
                         choices  = names(tests_tb),
                         selected = names(tests_tb)),

      hr(),
      h4("Add custom algorithm"),
      p(tags$em("Leave name blank to skip."),
        style = "font-size: 12px; color: gray; margin-bottom: 6px;"),

      # Custom algorithm 1
      textInput("c1_name", "Name:",        value = "", placeholder = "e.g. My Score"),
      numericInput("c1_se", "Sensitivity:", value = NA, min = 0, max = 1, step = 0.01),
      numericInput("c1_sp", "Specificity:", value = NA, min = 0, max = 1, step = 0.01),

      # Custom algorithm 2
      tags$br(),
      textInput("c2_name", "Name:",        value = "", placeholder = "e.g. My Score 2"),
      numericInput("c2_se", "Sensitivity:", value = NA, min = 0, max = 1, step = 0.01),
      numericInput("c2_sp", "Specificity:", value = NA, min = 0, max = 1, step = 0.01),

      hr(),
      h4("Reference strategies"),
      checkboxInput("show_treat_all",  "Show 'Treat all'",  value = TRUE),
      checkboxInput("show_treat_none", "Show 'Treat none'", value = TRUE),

      hr(),
      h4("Threshold settings"),
      sliderInput("thr_range", "Threshold range:",
                  min = 0.01, max = 0.60, value = c(0.01, 0.40), step = 0.01),
      sliderInput("thr_highlight", "Highlight threshold:",
                  min = 0.01, max = 0.60, value = 0.20, step = 0.01),

      hr(),
      downloadButton("download_data", "Download data (CSV)"),

      hr(),
      tags$p(
        tags$em(
          "For research and educational use only.",
          tags$br(),
          "Results do not constitute clinical guidance.",
          tags$br(),
          "Hosted on shinyapps.io free tier (25 active hrs/month)."
        ),
        style = "font-size: 11px; color: gray;"
      )
    ),

    mainPanel(
      tabsetPanel(
        tabPanel("Net benefit",
          br(),
          plotOutput("nb_plot", height = "500px"),
          br(),
          h4("Net benefit at highlighted threshold"),
          tableOutput("nb_table")
        ),
        tabPanel("Net interventions avoided",
          br(),
          p("Net interventions avoided per 100 patients vs 'Treat all'."),
          p("Only shown where model net benefit exceeds treat-all.",
            tags$em(" Requires 'Treat all' to be enabled.")),
          plotOutput("ni_plot", height = "500px")
        ),
        tabPanel("Se / Sp reference",
          br(),
          p("Sensitivity and specificity for all algorithms in this analysis."),
          tableOutput("sesp_table")
        ),
        tabPanel("Raw data",
          br(),
          tableOutput("raw_data")
        )
      )
    )
  )
)


## ---- Server ----

server <- function(input, output, session) {

  thresholds_r <- reactive({
    seq(max(0.001, input$thr_range[1]),
        min(0.999, input$thr_range[2]),
        by = 0.005)
  })

  # Resolve active algorithm list: pre-loaded selections + valid custom entries
  active_tests <- reactive({
    sel <- input$selected_algorithms
    out <- tests_tb[sel]

    if (custom_valid(input$c1_name, input$c1_se, input$c1_sp))
      out[[trimws(input$c1_name)]] <- list(sensitivity = input$c1_se,
                                           specificity = input$c1_sp)

    if (custom_valid(input$c2_name, input$c2_se, input$c2_sp))
      out[[trimws(input$c2_name)]] <- list(sensitivity = input$c2_se,
                                           specificity = input$c2_sp)
    out
  })

  nb_data <- reactive({
    prev  <- input$prev
    thrs  <- thresholds_r()
    tests <- active_tests()

    validate(need(length(tests) > 0, "Select or add at least one algorithm."))

    dfs <- lapply(names(tests), function(nm) {
      nb_from_metrics(
        se         = tests[[nm]]$sensitivity,
        sp         = tests[[nm]]$specificity,
        prev       = prev,
        thresholds = thrs,
        model_name = nm
      )
    })

    if (input$show_treat_all)  dfs <- c(dfs, list(nb_treat_all(prev, thrs)))
    if (input$show_treat_none) dfs <- c(dfs, list(nb_treat_none(thrs)))

    bind_rows(dfs) %>%
      mutate(overtreat_ratio = round(pt_to_tradeoff(threshold), 1))
  })

  nb_with_ni <- reactive({
    validate(need(input$show_treat_all,
                  "Enable 'Treat all' to compute net interventions avoided."))
    compute_net_reduction(nb_data())
  })

  # ---- Net benefit plot ----
  output$nb_plot <- renderPlot({
    df       <- nb_data()
    thrs     <- thresholds_r()
    thr_high <- min(max(input$thr_highlight, min(thrs)), max(thrs))

    df_ref  <- filter(df, model %in% c("Treat all", "Treat none"))
    df_algs <- filter(df, !model %in% c("Treat all", "Treat none"))

    p <- ggplot() +
      geom_line(
        data      = df_ref,
        aes(x = threshold, y = net_benefit, group = model),
        color     = "gray50", linewidth = 0.7, linetype = "dashed"
      ) +
      geom_line(
        data = df_algs,
        aes(x = threshold, y = net_benefit, color = model),
        linewidth = 0.9
      ) +
      geom_vline(xintercept = thr_high, linetype = "dotted", color = "gray30") +
      geom_hline(yintercept = 0,        linetype = "dotted", color = "gray50") +
      scale_x_continuous(
        name   = "Risk threshold  [(  ) = willing to overtreat per 1 true case avoided]",
        breaks = pretty(thrs, n = 8),
        labels = function(t) paste0(round(t, 2), "\n(", round(pt_to_tradeoff(t), 0), ")")
      ) +
      labs(
        y        = "Net benefit",
        color    = "Algorithm",
        subtitle = paste0("Prevalence = ", round(input$prev * 100, 0), "%")
      ) +
      theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank())

    # Direct labels for reference strategies (kept out of legend)
    label_x <- max(thrs) * 0.90
    if (input$show_treat_all) {
      ta_row <- df_ref %>% filter(model == "Treat all") %>%
        slice(which.min(abs(threshold - label_x)))
      p <- p + annotate("text", x = label_x, y = ta_row$net_benefit,
                        label = "Treat all", color = "gray40",
                        size = 3.5, hjust = -0.05, fontface = "italic")
    }
    if (input$show_treat_none) {
      p <- p + annotate("text", x = label_x, y = 0.002,
                        label = "Treat none", color = "gray40",
                        size = 3.5, hjust = -0.05, fontface = "italic")
    }
    p
  })

  # ---- Net benefit table at highlighted threshold ----
  output$nb_table <- renderTable({
    thr_high <- input$thr_highlight
    nb_data() %>%
      group_by(model) %>%
      slice(which.min(abs(threshold - thr_high))) %>%
      ungroup() %>%
      select(model, threshold, overtreat_ratio, net_benefit) %>%
      rename(
        Strategy          = model,
        Threshold         = threshold,
        `Overtreat ratio` = overtreat_ratio,
        `Net benefit`     = net_benefit
      ) %>%
      mutate(across(where(is.numeric), ~ round(.x, 4)))
  })

  # ---- Net interventions avoided plot ----
  output$ni_plot <- renderPlot({
    df <- nb_with_ni() %>%
      filter(!model %in% c("Treat all", "Treat none"),
             !is.na(net_reduction_per_100))

    thrs     <- thresholds_r()
    thr_high <- min(max(input$thr_highlight, min(thrs)), max(thrs))

    ggplot(df, aes(x = threshold, y = net_reduction_per_100, color = model)) +
      geom_line(linewidth = 0.9) +
      geom_hline(yintercept = 0,        linetype = "dotted", color = "gray50") +
      geom_vline(xintercept = thr_high, linetype = "dotted", color = "gray30") +
      scale_x_continuous(
        name   = "Risk threshold  [(  ) = willing to overtreat per 1 true case avoided]",
        breaks = pretty(thrs, n = 8),
        labels = function(t) paste0(round(t, 2), "\n(", round(pt_to_tradeoff(t), 0), ")")
      ) +
      labs(
        y        = "Net interventions avoided per 100 vs Treat all",
        color    = "Algorithm",
        subtitle = paste0("Prevalence = ", round(input$prev * 100, 0), "%")
      ) +
      theme_minimal(base_size = 13) +
      theme(panel.grid.minor = element_blank())
  })

  # ---- Se/Sp reference table ----
  output$sesp_table <- renderTable({
    tests <- active_tests()
    tibble(
      Algorithm   = names(tests),
      Sensitivity = sapply(tests, `[[`, "sensitivity"),
      Specificity = sapply(tests, `[[`, "specificity")
    )
  })

  # ---- Raw data ----
  output$raw_data <- renderTable({
    nb_with_ni() %>%
      select(model, threshold, overtreat_ratio, net_benefit, net_reduction_per_100) %>%
      mutate(across(where(is.numeric), ~ round(.x, 5)))
  })

  # ---- Download ----
  output$download_data <- downloadHandler(
    filename = function() paste0("dca_tb_", Sys.Date(), ".csv"),
    content  = function(file) write.csv(nb_with_ni(), file, row.names = FALSE)
  )
}

shinyApp(ui = ui, server = server)
