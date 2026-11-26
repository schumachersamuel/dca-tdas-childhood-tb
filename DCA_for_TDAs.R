# Decision Curve Analysis plotting function
# Binary tests only (sensitivity/specificity inputs)

library(ggplot2)

dca_plot <- function(tests, prevalence = 0.10, pt_range = c(0, 0.60), 
                     pt_step = 0.01, show_legend = TRUE, 
                     show_annotation = TRUE) {
  
  # Generate threshold probabilities
  pt <- seq(pt_range[1], pt_range[2], by = pt_step)
  
  # Calculate net benefit for treat all and treat none
  nb_all <- prevalence - (1 - prevalence) * pt / (1 - pt)
  nb_all[pt == 1] <- prevalence  # Avoid division by zero
  nb_none <- rep(0, length(pt))
  
  # Build data frame
  df <- data.frame(
    threshold = pt,
    treat_all = nb_all,
    treat_none = nb_none
  )
  
  # Calculate net benefit for each test
  for (test_name in names(tests)) {
    sens <- tests[[test_name]]$sensitivity
    spec <- tests[[test_name]]$specificity
    
    tp_rate <- prevalence * sens
    fp_rate <- (1 - prevalence) * (1 - spec)
    
    nb_test <- tp_rate - fp_rate * pt / (1 - pt)
    nb_test[pt == 1] <- tp_rate  # Avoid division by zero
    
    df[[test_name]] <- nb_test
  }
  
  # Separate reference strategies from tests for plotting
  df_ref <- df[, c("threshold", "treat_all", "treat_none")]
  df_tests <- df[, c("threshold", names(tests))]
  
  # Reshape tests only for legend
  df_tests_long <- reshape2::melt(df_tests, id.vars = "threshold", 
                                  variable.name = "algorithm", 
                                  value.name = "net_benefit")
  
  # Get y-axis range for annotation placement
  y_min <- min(c(df_ref$treat_all, df_ref$treat_none, df_tests_long$net_benefit), na.rm = TRUE)
  y_max <- max(c(df_ref$treat_all, df_ref$treat_none, df_tests_long$net_benefit), na.rm = TRUE)
  y_range <- y_max - y_min
  annotation_y <- y_min - 0.08 * y_range
  
  # Find positions for direct labels
  label_x <- pt_range[2] * 0.95  # 95% along x-axis
  label_idx <- which.min(abs(df_ref$threshold - label_x))
  treat_all_y <- df_ref$treat_all[label_idx]
  treat_none_y <- df_ref$treat_none[label_idx]
  
  # Plot
  p <- ggplot() +
    # Reference strategies (not in legend)
    geom_line(data = df_ref, aes(x = threshold, y = treat_all), 
              color = "#D55E00", linewidth = 1.2, linetype = "solid") +
    geom_line(data = df_ref, aes(x = threshold, y = treat_none), 
              color = "gray40", linewidth = 0.6, linetype = "dashed") +
    # Tests (in legend)
    geom_line(data = df_tests_long, 
              aes(x = threshold, y = net_benefit, color = algorithm), 
              linewidth = 0.8) +
    # Direct labels for reference strategies
    annotate("text", x = label_x, y = treat_all_y, 
             label = "Treat all", size = 3.5, color = "#D55E00", 
             hjust = -0.1, fontface = "bold") +
    annotate("text", x = label_x, y = treat_none_y, 
             label = "Treat none", size = 3.5, color = "gray40", 
             hjust = -0.1, fontface = "italic") +
    scale_color_manual(values = scales::hue_pal()(length(tests))) +
    scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, 0.1)) +
    scale_y_continuous(labels = scales::number_format(accuracy = 0.01)) +
    labs(
      x = "Threshold Probability",
      y = "Net Benefit",
      title = "Decision Curve Analysis",
      subtitle = paste0("Prevalence = ", prevalence * 100, "%"),
      color = "Algorithms"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = if(show_legend) "right" else "none",
      panel.grid.minor = element_blank()
    ) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "gray50")
  
  # Add custom annotations if requested
  if (show_annotation) {
    p <- p + 
      annotate("text", x = pt_range[1] + 0.1, y = annotation_y, 
               label = "← Fear missing cases", 
               size = 3.5, color = "darkred", hjust = 0, fontface = "italic") +
      annotate("text", x = pt_range[2] - 0.1, y = annotation_y, 
               label = "Fear overtreatment →", 
               size = 3.5, color = "darkblue", hjust = 1, fontface = "italic")
  }
  
  return(p)
}

# Define the ten algorithms and scores (pooled estimates from Gunasekera et al. 2023), including the WHO algorithm A and B scores
tests_tb <- list(
  "Marais criteria" = list(sensitivity = 0.17, specificity = 0.88),
  "Stegen-Toledo (cutoff 5)" = list(sensitivity = 0.52, specificity = 0.85),
  "Uganda NTLP" = list(sensitivity = 0.67, specificity = 0.61),
  "Desk Guide" = list(sensitivity = 0.76, specificity = 0.45),
  "Brazilian MoH (cutoff 30)" = list(sensitivity = 0.89, specificity = 0.34),
  "Keith Edward score" = list(sensitivity = 0.91, specificity = 0.23),
  "Marcy algorithm" = list(sensitivity = 0.83, specificity = 0.34),
  "Gunasekera algorithm" = list(sensitivity = 0.93, specificity = 0.16),
  "Algorithm A" = list(sensitivity = 0.86, specificity = 0.37),
  "Algorithm B" = list(sensitivity = 0.84, specificity = 0.30)
)

# Example usage:

# Plot with annotations (default)
dca_plot(tests_tb, prevalence = 0.10)

# Plot without annotations
dca_plot(tests_tb, prevalence = 0.10, show_annotation = FALSE)

# Plot subset of tests
dca_plot(tests_tb[c("Keith Edward score", "Algorithm A", "Algorithm B")], 
         prevalence = 0.1)

# Focus on narrow clinical range
dca_plot(tests_tb[c("Stegen-Toledo (cutoff 5)", "Algorithm A")], 
         prevalence = 0.10, 
         pt_range = c(0.05, 0.40))

# Convert threshold probability to harm trade-off ratio
pt_to_tradeoff <- function(pt) {
  # Returns number willing to treat unnecessarily per 1 true case
  # Formula: (1-pt)/pt
  ratio <- (1 - pt) / pt
  return(ratio)
}

# Examples:
pt_to_tradeoff(0.10)  # 9 - willing to treat 9 unnecessarily per 1 true case
pt_to_tradeoff(0.20)  # 4 - willing to treat 4 unnecessarily per 1 true case
pt_to_tradeoff(0.50)  # 1 - equal weight
pt_to_tradeoff(0.80)  # 0.25 - very conservative

# For displaying in text:
format_tradeoff <- function(pt) {
  ratio <- (1 - pt) / pt
  paste0("At ", pt * 100, "% threshold: willing to treat ", 
         round(ratio, 1), " people unnecessarily per 1 true case")
}

format_tradeoff(0.10)
format_tradeoff(0.20)
format_tradeoff(0.50)

# Vectorized version for tables:
pts <- seq(0.05, 0.95, by = 0.05)
data.frame(
  threshold_pct = pts * 100,
  willing_to_overtreat = round((1 - pts) / pts, 1)
)