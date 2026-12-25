# Distribution Explorer: synthetic data + interactive visuals for teaching
# First time only: install.packages(c("shiny", "ggplot2"))
# Run: open in RStudio and click "Run App"
library(shiny)
library(ggplot2)

# ---- 1. Distribution catalogue --------------------------------------------
# P(id, label, min, max, default, step) describes one slider
P <- function(id, label, min, max, value, step) as.list(environment())

D <- function(type, params, r, d, p, q, mean, var, note) as.list(environment())

dists <- list(
  "Bernoulli" = D("discrete", list(P("p","p (success)",0,1,.3,.01)),
    function(n,a) rbinom(n,1,a$p), function(x,a) dbinom(x,1,a$p),
    function(x,a) pbinom(x,1,a$p), function(u,a) qbinom(u,1,a$p),
    function(a) a$p, function(a) a$p*(1-a$p),
    "One yes/no trial, such as a single coin flip."),
  "Binomial" = D("discrete", list(P("n","Trials",1,100,20,1), P("p","p (success)",0,1,.5,.01)),
    function(n,a) rbinom(n,a$n,a$p), function(x,a) dbinom(x,a$n,a$p),
    function(x,a) pbinom(x,a$n,a$p), function(u,a) qbinom(u,a$n,a$p),
    function(a) a$n*a$p, function(a) a$n*a$p*(1-a$p),
    "Number of successes in n independent trials."),
  "Poisson" = D("discrete", list(P("l","Rate (lambda)",.1,40,4,.1)),
    function(n,a) rpois(n,a$l), function(x,a) dpois(x,a$l),
    function(x,a) ppois(x,a$l), function(u,a) qpois(u,a$l),
    function(a) a$l, function(a) a$l,
    "Count of events in a fixed interval. Mean equals variance."),
  "Geometric" = D("discrete", list(P("p","p (success)",.02,1,.25,.01)),
    function(n,a) rgeom(n,a$p), function(x,a) dgeom(x,a$p),
    function(x,a) pgeom(x,a$p), function(u,a) qgeom(u,a$p),
    function(a) (1-a$p)/a$p, function(a) (1-a$p)/a$p^2,
    "Failures before the first success (R's definition)."),
  "Negative binomial" = D("discrete", list(P("r","Successes needed",1,30,5,1), P("p","p (success)",.05,1,.5,.01)),
    function(n,a) rnbinom(n,a$r,a$p), function(x,a) dnbinom(x,a$r,a$p),
    function(x,a) pnbinom(x,a$r,a$p), function(u,a) qnbinom(u,a$r,a$p),
    function(a) a$r*(1-a$p)/a$p, function(a) a$r*(1-a$p)/a$p^2,
    "Failures before the r-th success."),
  "Hypergeometric" = D("discrete", list(P("m","Successes in population",1,100,20,1),
      P("f","Failures in population",1,100,30,1), P("k","Draws",1,100,10,1)),
    function(n,a) rhyper(n,a$m,a$f,a$k), function(x,a) dhyper(x,a$m,a$f,a$k),
    function(x,a) phyper(x,a$m,a$f,a$k), function(u,a) qhyper(u,a$m,a$f,a$k),
    function(a) a$k*a$m/(a$m+a$f),
    function(a) { N <- a$m+a$f; a$k*(a$m/N)*(a$f/N)*(N-a$k)/(N-1) },
    "Successes when drawing without replacement."),
  "Discrete uniform" = D("discrete", list(P("a","Minimum",0,20,1,1), P("b","Maximum",1,40,6,1)),
    function(n,a) a$a - 1 + sample.int(a$b-a$a+1, n, TRUE),
    function(x,a) ifelse(x>=a$a & x<=a$b & x==round(x), 1/(a$b-a$a+1), 0),
    function(x,a) pmin(pmax((floor(x)-a$a+1)/(a$b-a$a+1),0),1),
    function(u,a) a$a - 1 + pmax(ceiling(u*(a$b-a$a+1)),1),
    function(a) (a$a+a$b)/2, function(a) ((a$b-a$a+1)^2-1)/12,
    "Every whole number is equally likely, like a fair die."),

  "Uniform" = D("continuous", list(P("a","Minimum",-10,10,0,.5), P("b","Maximum",-9,20,5,.5)),
    function(n,a) runif(n,a$a,a$b), function(x,a) dunif(x,a$a,a$b),
    function(x,a) punif(x,a$a,a$b), function(u,a) qunif(u,a$a,a$b),
    function(a) (a$a+a$b)/2, function(a) (a$b-a$a)^2/12,
    "Constant density between two limits."),
  "Normal" = D("continuous", list(P("m","Mean",-10,10,0,.5), P("s","SD",.1,10,1,.1)),
    function(n,a) rnorm(n,a$m,a$s), function(x,a) dnorm(x,a$m,a$s),
    function(x,a) pnorm(x,a$m,a$s), function(u,a) qnorm(u,a$m,a$s),
    function(a) a$m, function(a) a$s^2,
    "The mean moves the bell; the SD stretches it."),
  "Exponential" = D("continuous", list(P("l","Rate",.1,5,1,.1)),
    function(n,a) rexp(n,a$l), function(x,a) dexp(x,a$l),
    function(x,a) pexp(x,a$l), function(u,a) qexp(u,a$l),
    function(a) 1/a$l, function(a) 1/a$l^2,
    "Waiting time between Poisson events. It is memoryless."),
  "Gamma" = D("continuous", list(P("k","Shape",.5,20,2,.5), P("l","Rate",.1,5,1,.1)),
    function(n,a) rgamma(n,a$k,a$l), function(x,a) dgamma(x,a$k,a$l),
    function(x,a) pgamma(x,a$k,a$l), function(u,a) qgamma(u,a$k,a$l),
    function(a) a$k/a$l, function(a) a$k/a$l^2,
    "Waiting time for several events. Shape 1 gives the exponential."),
  "Beta" = D("continuous", list(P("a","Alpha",.2,20,2,.1), P("b","Beta",.2,20,5,.1)),
    function(n,a) rbeta(n,a$a,a$b), function(x,a) dbeta(x,a$a,a$b),
    function(x,a) pbeta(x,a$a,a$b), function(u,a) qbeta(u,a$a,a$b),
    function(a) a$a/(a$a+a$b), function(a) a$a*a$b/((a$a+a$b)^2*(a$a+a$b+1)),
    "A distribution for proportions, between 0 and 1."),
  "Chi-square" = D("continuous", list(P("v","Degrees of freedom",1,50,4,1)),
    function(n,a) rchisq(n,a$v), function(x,a) dchisq(x,a$v),
    function(x,a) pchisq(x,a$v), function(u,a) qchisq(u,a$v),
    function(a) a$v, function(a) 2*a$v,
    "Sum of squared standard normals."),
  "Student t" = D("continuous", list(P("v","Degrees of freedom",1,60,5,1)),
    function(n,a) rt(n,a$v), function(x,a) dt(x,a$v),
    function(x,a) pt(x,a$v), function(u,a) qt(u,a$v),
    function(a) if (a$v>1) 0 else NA, function(a) if (a$v>2) a$v/(a$v-2) else NA,
    "Heavier tails than the normal; approaches it as df grows."),
  "F" = D("continuous", list(P("u","Numerator df",1,60,5,1), P("v","Denominator df",1,60,20,1)),
    function(n,a) rf(n,a$u,a$v), function(x,a) df(x,a$u,a$v),
    function(x,a) pf(x,a$u,a$v), function(u,a) qf(u,a$u,a$v),
    function(a) if (a$v>2) a$v/(a$v-2) else NA,
    function(a) if (a$v>4) 2*a$v^2*(a$u+a$v-2)/(a$u*(a$v-2)^2*(a$v-4)) else NA,
    "Ratio of two scaled chi-squares, used in ANOVA."),
  "Log-normal" = D("continuous", list(P("m","Mean of log",-2,3,0,.1), P("s","SD of log",.1,2,.5,.1)),
    function(n,a) rlnorm(n,a$m,a$s), function(x,a) dlnorm(x,a$m,a$s),
    function(x,a) plnorm(x,a$m,a$s), function(u,a) qlnorm(u,a$m,a$s),
    function(a) exp(a$m+a$s^2/2), function(a) (exp(a$s^2)-1)*exp(2*a$m+a$s^2),
    "Its logarithm is normal. Right-skewed, like incomes."),
  "Weibull" = D("continuous", list(P("k","Shape",.5,10,1.5,.1), P("s","Scale",.5,10,2,.5)),
    function(n,a) rweibull(n,a$k,a$s), function(x,a) dweibull(x,a$k,a$s),
    function(x,a) pweibull(x,a$k,a$s), function(u,a) qweibull(u,a$k,a$s),
    function(a) a$s*gamma(1+1/a$k),
    function(a) a$s^2*(gamma(1+2/a$k)-gamma(1+1/a$k)^2),
    "Time to failure. Shape controls whether risk falls or rises."),
  "Logistic" = D("continuous", list(P("m","Location",-10,10,0,.5), P("s","Scale",.1,5,1,.1)),
    function(n,a) rlogis(n,a$m,a$s), function(x,a) dlogis(x,a$m,a$s),
    function(x,a) plogis(x,a$m,a$s), function(u,a) qlogis(u,a$m,a$s),
    function(a) a$m, function(a) a$s^2*pi^2/3,
    "Bell-shaped with an S-shaped CDF (logistic regression)."),
  "Cauchy" = D("continuous", list(P("m","Location",-10,10,0,.5), P("s","Scale",.1,5,1,.1)),
    function(n,a) rcauchy(n,a$m,a$s), function(x,a) dcauchy(x,a$m,a$s),
    function(x,a) pcauchy(x,a$m,a$s), function(u,a) qcauchy(u,a$m,a$s),
    function(a) NA, function(a) NA,
    "No mean or variance: watch the running average never settle.")
)

check <- function(name, a) {
  if (name == "Uniform" && a$a >= a$b) return("Set the maximum above the minimum.")
  if (name == "Discrete uniform" && a$a > a$b) return("Set the maximum at or above the minimum.")
  if (name == "Hypergeometric" && a$k > a$m + a$f) return("Draws cannot exceed the population.")
  NULL
}

# Theoretical curve over a sensible range
curve_data <- function(s, name, a) {
  tail <- if (name == "Cauchy") .03 else .001
  lo <- s$q(tail, a); hi <- s$q(1 - tail, a)
  if (s$type == "discrete") x <- seq(lo, hi)
  else {
    if (name %in% c("Uniform")) { pad <- (hi-lo)*.1; lo <- lo-pad; hi <- hi+pad }
    x <- seq(lo, hi, length.out = 600)
  }
  y <- s$d(x, a); y[!is.finite(y)] <- NA
  data.frame(x = x, y = y, cdf = s$p(x, a))
}

# ---- 2. Interface ---------------------------------------------------------
ui <- fluidPage(
  titlePanel("Distribution explorer"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("dist", "Distribution", list(
        Discrete = names(dists)[sapply(dists, `[[`, "type") == "discrete"],
        Continuous = names(dists)[sapply(dists, `[[`, "type") == "continuous"]),
        selected = "Normal"),
      uiOutput("sliders"),
      sliderInput("n", "Sample size", 10, 10000, 500, 10),
      numericInput("seed", "Random seed", 123),
      actionButton("resample", "Draw new sample"),
      hr(),
      actionButton("freeze", "Freeze curve to compare"),
      actionButton("clear", "Clear"),
      hr(),
      downloadButton("dl", "This sample (CSV)"),
      downloadButton("dl_all", "All distributions (CSV)")
    ),
    mainPanel(width = 9,
      textOutput("note"),
      tableOutput("stats"),
      tabsetPanel(
        tabPanel("Shape", plotOutput("shape", height = 420),
                 sliderInput("bins", "Histogram bins (continuous)", 10, 100, 40)),
        tabPanel("Cumulative", plotOutput("cdf", height = 420)),
        tabPanel("Probability", uiOutput("bounds"), h4(textOutput("prob")),
                 plotOutput("area", height = 350)),
        tabPanel("Law of large numbers", plotOutput("lln", height = 420)),
        tabPanel("Central limit theorem",
                 sliderInput("m", "Observations per sample mean", 1, 200, 5),
                 plotOutput("clt", height = 380)),
        tabPanel("Data", tableOutput("head"))
      )
    )
  )
)

# ---- 3. Server ------------------------------------------------------------
server <- function(input, output, session) {
  spec <- reactive(dists[[input$dist]])
  key <- function(id) paste0(make.names(input$dist), "_", id)

  output$sliders <- renderUI(lapply(spec()$params, function(p)
    sliderInput(key(p$id), p$label, p$min, p$max, p$value, p$step)))

  pars <- reactive({
    ids <- sapply(spec()$params, `[[`, "id")
    a <- setNames(lapply(ids, function(i) input[[key(i)]]), ids)
    req(!any(sapply(a, is.null)))
    msg <- check(input$dist, a)
    validate(need(is.null(msg), msg))
    a
  })

  x <- reactive({
    req(input$n, input$seed)
    set.seed(input$seed + input$resample)
    spec()$r(input$n, pars())
  })
  theory <- reactive(curve_data(spec(), input$dist, pars()))

  frozen <- reactiveVal(NULL)
  observeEvent(input$freeze, frozen(theory()))
  observeEvent(list(input$clear, input$dist), frozen(NULL))

  output$note <- renderText(spec()$note)

  output$stats <- renderTable({
    a <- pars(); s <- spec()
    data.frame(Measure = c("Mean", "Variance"),
               Theoretical = c(s$mean(a), s$var(a)),
               Sample = c(mean(x()), var(x())))
  }, digits = 3, na = "undefined")

  output$shape <- renderPlot({
    t <- theory(); v <- x(); old <- frozen()
    if (spec()$type == "discrete") {
      h <- data.frame(x = t$x, y = tabulate(match(v, t$x), nrow(t)) / length(v))
      g <- ggplot() + geom_col(data = h, aes(x, y), fill = "#9ecae1") +
        geom_point(data = t, aes(x, y), colour = "#08306b", size = 3)
      if (!is.null(old)) g <- g + geom_point(data = old, aes(x, y), colour = "#d94801", shape = 1, size = 3)
    } else {
      br <- seq(min(t$x), max(t$x), length.out = input$bins + 1)
      w <- diff(br)[1]
      inside <- v[v >= br[1] & v <= max(br)]
      counts <- tabulate(findInterval(inside, br, rightmost.closed = TRUE), input$bins)
      h <- data.frame(x = head(br, -1) + w/2, y = counts / (length(v) * w))
      g <- ggplot() + geom_col(data = h, aes(x, y), width = w, fill = "#9ecae1", colour = "white") +
        geom_line(data = t, aes(x, y), colour = "#08306b", linewidth = 1.2)
      if (!is.null(old)) g <- g + geom_line(data = old, aes(x, y), colour = "#d94801", linetype = 2, linewidth = 1)
      # stop infinite spikes (e.g. Beta with alpha < 1) from flattening the plot
      cap <- quantile(t$y, .95, na.rm = TRUE) * 3
      if (max(t$y, na.rm = TRUE) > cap) g <- g + coord_cartesian(ylim = c(0, cap))
    }
    g + labs(x = "x", y = if (spec()$type == "discrete") "Probability" else "Density",
             caption = "Light blue: sample. Dark blue: theory. Orange: frozen curve.") +
      theme_minimal(base_size = 15)
  })

  output$cdf <- renderPlot({
    g <- ggplot(theory(), aes(x, cdf)) +
      stat_ecdf(data = data.frame(x = x()), aes(x), inherit.aes = FALSE, colour = "#6baed6", linewidth = 1.5) +
      geom_step(colour = "#08306b", linewidth = 1, direction = "hv")
    if (!is.null(frozen())) g <- g + geom_step(data = frozen(), colour = "#d94801", linetype = 2)
    g + coord_cartesian(xlim = range(theory()$x)) +
      labs(y = "P(X <= x)", caption = "Light: sample (ECDF). Dark: theory.") +
      theme_minimal(base_size = 15)
  })

  output$bounds <- renderUI({
    defaults <- setNames(lapply(spec()$params, `[[`, "value"), sapply(spec()$params, `[[`, "id"))
    q <- round(spec()$q(c(.25, .75), defaults), 2)
    fluidRow(column(3, numericInput(key("lo"), "From a", q[1])),
             column(3, numericInput(key("hi"), "To b", q[2])))
  })

  limits <- reactive({
    lim <- c(input[[key("lo")]], input[[key("hi")]])
    req(length(lim) == 2, !anyNA(lim))
    validate(need(lim[1] <= lim[2], "a must not exceed b."))
    lim
  })

  output$prob <- renderText({
    l <- limits(); s <- spec(); a <- pars()
    below <- if (s$type == "discrete") ceiling(l[1]) - 1 else l[1]
    sprintf("P(%g <= X <= %g) = %.4f (in this sample: %.4f)", l[1], l[2],
            s$p(l[2], a) - s$p(below, a), mean(x() >= l[1] & x() <= l[2]))
  })

  output$area <- renderPlot({
    t <- theory(); l <- limits()
    t$inside <- t$x >= l[1] & t$x <= l[2]
    g <- ggplot(t, aes(x, y))
    g <- if (spec()$type == "discrete") g + geom_col(aes(fill = inside)) else
      g + geom_area(data = t[t$inside, ], fill = "#2171b5") + geom_line()
    g + scale_fill_manual(values = c("FALSE" = "grey80", "TRUE" = "#2171b5"), guide = "none") +
      theme_minimal(base_size = 15)
  })

  output$lln <- renderPlot({
    v <- x(); mu <- spec()$mean(pars())
    g <- ggplot(data.frame(n = seq_along(v), avg = cumsum(v) / seq_along(v)), aes(n, avg)) +
      geom_line(colour = "#2171b5") +
      labs(x = "Number of observations", y = "Running mean") + theme_minimal(base_size = 15)
    if (!is.na(mu)) g <- g + geom_hline(yintercept = mu, linetype = 2, colour = "#d94801")
    g
  })

  output$clt <- renderPlot({
    a <- pars(); s <- spec(); m <- input$m; reps <- 2000
    set.seed(input$seed + input$resample)
    means <- colMeans(matrix(s$r(m * reps, a), nrow = m))
    mu <- s$mean(a); v <- s$var(a)
    g <- ggplot(data.frame(means), aes(means)) +
      geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "#9ecae1", colour = "white") +
      labs(x = paste("Mean of", m, "observations (2000 repeats)"), y = "Density") +
      theme_minimal(base_size = 15)
    if (!is.na(mu) && !is.na(v) && v > 0)
      g <- g + stat_function(fun = dnorm, args = list(mean = mu, sd = sqrt(v / m)),
                             colour = "#d94801", linewidth = 1.2)
    g
  })

  output$head <- renderTable(head(data.frame(id = seq_along(x()), value = x()), 20), digits = 4)

  output$dl <- downloadHandler(
    function() paste0(make.names(input$dist), "_sample.csv"),
    function(file) write.csv(data.frame(id = seq_along(x()), value = x()), file, row.names = FALSE))

  # One long-format file: every distribution at its default settings
  output$dl_all <- downloadHandler(
    "all_distributions.csv",
    function(file) {
      set.seed(input$seed)
      all <- do.call(rbind, lapply(names(dists), function(nm) {
        s <- dists[[nm]]
        a <- setNames(lapply(s$params, `[[`, "value"), sapply(s$params, `[[`, "id"))
        data.frame(distribution = nm, type = s$type, id = seq_len(input$n),
                   value = s$r(input$n, a),
                   parameters = paste(names(a), unlist(a), sep = "=", collapse = "; "))
      }))
      write.csv(all, file, row.names = FALSE)
    })
}

shinyApp(ui, server)
