# Statistics Tutor: synthetic data, interactive plots, worked calculations
# install.packages(c("shiny", "bslib", "plotly"))
library(shiny)
library(bslib)
library(plotly)

tab <- function(title, id, controls, ...) {
  nav_panel(title, layout_sidebar(
    sidebar = sidebar(controls,
      numericInput(paste0(id, "_seed"), "Random seed", 123),
      downloadButton(paste0(id, "_dl"), "Download data")),
    ...))
}

ui <- page_navbar(
  title = "Stats Tutor",

  tab("Regression", "reg", tagList(
      sliderInput("reg_n", "Sample size", 10, 300, 50),
      sliderInput("b0", "True intercept", -10, 10, 2, 0.5),
      sliderInput("b1", "True slope", -5, 5, 1.5, 0.1),
      sliderInput("sigma", "Noise SD", 0.5, 15, 3, 0.5),
      h6("Student's guess"),
      sliderInput("g0", "Guess intercept", -10, 10, 0, 0.5),
      sliderInput("g1", "Guess slope", -5, 5, 0, 0.1)),
    plotlyOutput("reg_plot"), verbatimTextOutput("reg_calc")),

  tab("Clustering", "cl", tagList(
      sliderInput("cl_n", "Points per cluster", 20, 200, 60),
      sliderInput("true_k", "True clusters", 2, 5, 3),
      sliderInput("sep", "Separation", 0, 10, 5, 0.5),
      sliderInput("k", "k used by k-means", 2, 8, 3)),
    plotlyOutput("cl_plot"), plotlyOutput("elbow"), verbatimTextOutput("cl_calc")),

  tab("ANOVA", "av", tagList(
      sliderInput("groups", "Groups", 3, 5, 3),
      sliderInput("av_n", "Per group", 5, 100, 20),
      sliderInput("effect", "Step between group means", 0, 10, 3, 0.5),
      sliderInput("av_sd", "Within-group SD", 1, 20, 8)),
    plotlyOutput("av_plot"), verbatimTextOutput("av_calc")),

  tab("t-test", "tt", tagList(
      sliderInput("tt_n", "Per group", 5, 200, 30),
      sliderInput("diff", "True mean difference", -10, 10, 4, 0.5),
      sliderInput("tt_sd", "SD", 1, 20, 10),
      sliderInput("alpha", "Alpha", 0.01, 0.10, 0.05, 0.01)),
    plotlyOutput("tt_plot"), verbatimTextOutput("tt_calc")),

  tab("Central Limit Theorem", "clt", tagList(
      selectInput("pop", "Population", c("Exponential", "Uniform", "Bimodal")),
      sliderInput("clt_n", "Sample size", 1, 100, 5),
      sliderInput("reps", "Number of samples", 100, 5000, 1000, 100)),
    plotlyOutput("clt_plot"), verbatimTextOutput("clt_calc"))
)

server <- function(input, output, session) {
  save_csv <- function(data, name) {
    downloadHandler(name, function(file) write.csv(data(), file, row.names = FALSE))
  }

  # ---- Linear regression ----
  reg <- reactive({
    set.seed(input$reg_seed)
    x <- runif(input$reg_n, 0, 10)
    data.frame(x = x, y = input$b0 + input$b1 * x + rnorm(input$reg_n, 0, input$sigma))
  })

  output$reg_plot <- renderPlotly({
    d <- reg()
    d$fit <- fitted(lm(y ~ x, d))
    d <- d[order(d$x), ]
    plot_ly(d, x = ~x) |>
      add_segments(xend = ~x, y = ~y, yend = ~fit, name = "Residuals",
                   line = list(color = "gray")) |>
      add_markers(y = ~y, name = "Data") |>
      add_lines(y = ~fit, name = "Least squares") |>
      add_lines(y = input$g0 + input$g1 * d$x, name = "Guess")
  })

  output$reg_calc <- renderPrint({
    d <- reg()
    sxy <- sum((d$x - mean(d$x)) * (d$y - mean(d$y)))
    sxx <- sum((d$x - mean(d$x))^2)
    b1 <- sxy / sxx
    b0 <- mean(d$y) - b1 * mean(d$x)
    sse <- sum((d$y - b0 - b1 * d$x)^2)
    sst <- sum((d$y - mean(d$y))^2)
    cat(sprintf("Slope     = Sxy / Sxx = %.2f / %.2f = %.3f\n", sxy, sxx, b1))
    cat(sprintf("Intercept = ybar - slope * xbar = %.3f\n", b0))
    cat(sprintf("R-squared = 1 - SSE/SST = %.3f\n", 1 - sse / sst))
    cat(sprintf("Best SSE = %.2f | Guess SSE = %.2f\n\n", sse,
                sum((d$y - input$g0 - input$g1 * d$x)^2)))
    print(summary(lm(y ~ x, d)))
  })

  # ---- Clustering ----
  cl <- reactive({
    set.seed(input$cl_seed)
    g <- rep(seq_len(input$true_k), each = input$cl_n)
    angle <- 2 * pi * g / input$true_k
    data.frame(x = input$sep * cos(angle) + rnorm(length(g)),
               y = input$sep * sin(angle) + rnorm(length(g)),
               true = factor(g))
  })

  km <- reactive({
    set.seed(input$cl_seed)
    kmeans(cl()[, c("x", "y")], input$k, nstart = 20)
  })

  output$cl_plot <- renderPlotly({
    d <- cl()
    d$found <- factor(km()$cluster)
    plot_ly(d, x = ~x, y = ~y, color = ~found, symbol = ~true,
            type = "scatter", mode = "markers")
  })

  output$elbow <- renderPlotly({
    set.seed(input$cl_seed)
    wss <- sapply(1:8, function(k)
      kmeans(cl()[, c("x", "y")], k, nstart = 20)$tot.withinss)
    plot_ly(x = 1:8, y = wss, type = "scatter", mode = "lines+markers") |>
      layout(title = "Elbow plot", xaxis = list(title = "k"),
             yaxis = list(title = "Within-cluster SS"))
  })

  output$cl_calc <- renderPrint({
    m <- km()
    cat(sprintf("Total SS = %.1f\nWithin SS = %.1f\nBetween SS = %.1f\n",
                m$totss, m$tot.withinss, m$betweenss))
    cat(sprintf("Variance explained = %.1f%%\n\n", 100 * m$betweenss / m$totss))
    print(table(True = cl()$true, Found = m$cluster))
  })

  # ---- One-way ANOVA ----
  av <- reactive({
    set.seed(input$av_seed)
    g <- rep(seq_len(input$groups), each = input$av_n)
    data.frame(group = factor(LETTERS[g]),
               y = rnorm(length(g), 50 + input$effect * (g - 1), input$av_sd))
  })

  output$av_plot <- renderPlotly({
    plot_ly(av(), x = ~group, y = ~y, color = ~group, type = "box",
            boxpoints = "all", jitter = 0.4, pointpos = 0)
  })

  output$av_calc <- renderPrint({
    d <- av()
    means <- ave(d$y, d$group)
    ssb <- sum((means - mean(d$y))^2)
    ssw <- sum((d$y - means)^2)
    df1 <- nlevels(d$group) - 1
    df2 <- nrow(d) - nlevels(d$group)
    f <- (ssb / df1) / (ssw / df2)
    cat(sprintf("SS between = %.1f (df = %d)\nSS within  = %.1f (df = %d)\n",
                ssb, df1, ssw, df2))
    cat(sprintf("F = %.3f, p = %.4g, eta-squared = %.3f\n\n",
                f, pf(f, df1, df2, lower.tail = FALSE), ssb / (ssb + ssw)))
    print(TukeyHSD(aov(y ~ group, d)))
  })

  # ---- Two-sample Welch t-test ----
  tt <- reactive({
    set.seed(input$tt_seed)
    n <- input$tt_n
    data.frame(group = rep(c("Control", "Treatment"), each = n),
               y = c(rnorm(n, 50, input$tt_sd),
                     rnorm(n, 50 + input$diff, input$tt_sd)))
  })

  test <- reactive(t.test(y ~ group, data = tt(), conf.level = 1 - input$alpha))

  output$tt_plot <- renderPlotly({
    t0 <- unname(test()$statistic)
    df <- unname(test()$parameter)
    lim <- max(5, abs(t0) + 1)
    x <- seq(-lim, lim, length.out = 600)
    crit <- qt(1 - input$alpha / 2, df)
    plot_ly(x = x) |>
      add_lines(y = dt(x, df), name = "Null distribution") |>
      add_lines(y = ifelse(abs(x) > crit, dt(x, df), 0), fill = "tozeroy",
                name = "Rejection region") |>
      add_segments(x = t0, xend = t0, y = 0, yend = 0.4, name = "Observed t")
  })

  output$tt_calc <- renderPrint({
    d <- tt()
    m <- tapply(d$y, d$group, mean)
    v <- tapply(d$y, d$group, var)
    se <- sqrt(sum(v / input$tt_n))
    r <- test()
    cat("H0: the two population means are equal\n")
    cat(sprintf("t = (%.2f - %.2f) / %.3f = %.3f\n", m[1], m[2], se, r$statistic))
    cat(sprintf("Welch df = %.1f, p = %.4g\n", r$parameter, r$p.value))
    cat(sprintf("%g%% CI (Control - Treatment): %.2f to %.2f\n",
                100 * (1 - input$alpha), r$conf.int[1], r$conf.int[2]))
    cat("Decision:", if (r$p.value < input$alpha) "reject H0" else "fail to reject H0", "\n")
    power <- power.t.test(n = input$tt_n, delta = abs(input$diff), sd = input$tt_sd,
                          sig.level = input$alpha, strict = TRUE)$power
    cat(sprintf("Approximate power at the true difference: %.2f\n", power))
  })

  # ---- Central Limit Theorem ----
  draw <- function(n) {
    switch(input$pop,
      Exponential = rexp(n),
      Uniform = runif(n),
      Bimodal = rnorm(n, sample(c(-2, 2), n, replace = TRUE)))
  }

  clt <- reactive({
    set.seed(input$clt_seed)
    data.frame(sample_mean = replicate(input$reps, mean(draw(input$clt_n))))
  })

  output$clt_plot <- renderPlotly({
    s <- clt()$sample_mean
    x <- seq(min(s), max(s), length.out = 200)
    plot_ly() |>
      add_histogram(x = s, histnorm = "probability density", name = "Sample means") |>
      add_lines(x = x, y = dnorm(x, mean(s), sd(s)), name = "Normal curve")
  })

  output$clt_calc <- renderPrint({
    pop_sd <- switch(input$pop, Exponential = 1, Uniform = sqrt(1 / 12),
                     Bimodal = sqrt(5))
    cat(sprintf("Mean of sample means: %.3f\n", mean(clt()$sample_mean)))
    cat(sprintf("Observed SE: %.3f\n", sd(clt()$sample_mean)))
    cat(sprintf("Theoretical SE = sigma / sqrt(n) = %.3f\n", pop_sd / sqrt(input$clt_n)))
  })

  output$reg_dl <- save_csv(reg, "regression.csv")
  output$cl_dl <- save_csv(cl, "clusters.csv")
  output$av_dl <- save_csv(av, "anova.csv")
  output$tt_dl <- save_csv(tt, "ttest.csv")
  output$clt_dl <- save_csv(clt, "sample_means.csv")
}

shinyApp(ui, server)
