# ------------------------------
# 1) Load Libraries
# ------------------------------
library(openxlsx)

# ------------------------------
# 2) Read AUC data from Excel sheets
# ------------------------------
file_path <- "ElasticNet_AUC_Summary_AllOutcomes.xlsx"

# Underweight
uw_data <- openxlsx::read.xlsx(xlsxFile = file_path, sheet = "Underweight")
thres_values     <- uw_data$Threshold
avg_auc_weight   <- uw_data$AvgAUC
lower_auc_weight <- uw_data$Lower95CI
upper_auc_weight <- uw_data$Upper95CI

# Stunted
st_data <- openxlsx::read.xlsx(xlsxFile = file_path, sheet = "Stunted")
avg_auc_stunted   <- st_data$AvgAUC
lower_auc_stunted <- st_data$Lower95CI
upper_auc_stunted <- st_data$Upper95CI

# Wasted
ws_data <- openxlsx::read.xlsx(xlsxFile = file_path, sheet = "Wasted")
avg_auc_wasted   <- ws_data$AvgAUC
lower_auc_wasted <- ws_data$Lower95CI
upper_auc_wasted <- ws_data$Upper95CI

# ------------------------------
# 3) Plot AUC vs. Threshold
# ------------------------------
x_range <- range(thres_values)
y_range <- c(0.45, max(upper_auc_weight, upper_auc_stunted, upper_auc_wasted))

png("threshold_vs_auc_negative_weight_length_with_CI.png", width = 1000, height = 700)
par(mar = c(9, 9, 7, 2.1), cex.lab = 2.5, cex.axis = 2.8, cex.main = 3.5)

# Plot empty canvas without axes
plot(thres_values, avg_auc_weight,
     type = "n",
     xlim = x_range,
     ylim = y_range,
     xlab = "",
     ylab = "",
     main = "Threshold vs. AUC \n (Clinical-Only Variables)",
     axes = FALSE)

# Add custom axes with same size ticks
axis(1, cex.axis = 3)
axis(2, cex.axis = 3)
box()

# Axis labels
mtext("Threshold on z-score",
      side = 1, line =5, cex = 3, font = 2 )
mtext("AUC", side = 2, line = 5, cex = 3, font = 2 )

# Random classifier reference line
abline(h = 0.5, lty = 2, lwd = 2, col = "darkgray")
text(x = min(thres_values) + 0.05, y = 0.51, labels = "Random classifier",
     col = "darkgray", cex = 2.5, adj = 0)

# CI polygons
polygon(c(thres_values, rev(thres_values)),
        c(upper_auc_weight, rev(lower_auc_weight)),
        col = rgb(0, 1, 0, 0.2), border = NA)

polygon(c(thres_values, rev(thres_values)),
        c(upper_auc_stunted, rev(lower_auc_stunted)),
        col = rgb(0, 0, 1, 0.2), border = NA)

polygon(c(thres_values, rev(thres_values)),
        c(upper_auc_wasted, rev(lower_auc_wasted)),
        col = rgb(1, 0, 0, 0.2), border = NA)

# AUC lines
lines(thres_values, avg_auc_weight, type = "b", pch = 16, col = "green", lwd = 4)
lines(thres_values, avg_auc_stunted, type = "b", pch = 16, col = "blue", lwd = 4)
lines(thres_values, avg_auc_wasted, type = "b", pch = 16, col = "red", lwd = 4)

# Legend
legend("bottomright",
       legend = c("Underweight (with 95% CI)", "Stunting (with 95% CI)", "Wasting (with 95% CI)"),
       col    = c("green", "blue", "red"),
       pch    = 19,
       lwd    = 2,
       cex    = 2.5)

dev.off()
