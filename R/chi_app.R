#' Launch a guided Shiny interface for chi-square tests
#'
#' A CSV-based interface to [chi_test()]. The example table changes with the
#' problem and data type; uploaded data are previewed before testing.
#' Custom R expressions are evaluated locally and should only be used with
#' code the user trusts.
#'
#' @return Invisibly returns the Shiny application object after launching it.
#' @export
chi_app <- function() {
  if (!requireNamespace("shiny", quietly=TRUE))
    stop("Install the 'shiny' package to use chi_app().")
  ui <- shiny::fluidPage(
    shiny::titlePanel("RChiSquare: Chi-square tests"),
    shiny::sidebarLayout(
      shiny::tags$div(class="col-sm-4", shiny::tags$div(class="well",
        shiny::tags$h4("1. Choose your test"),
        shiny::radioButtons("problem", "What do you want to test?",
                           c("Goodness-of-fit"="gof", "Two samples"="2sample")),
        shiny::radioButtons("type", "Data type",
                           c("Continuous"="continuous", "Discrete"="discrete"),
                           inline=TRUE),
        shiny::tags$h4("2. Upload CSV"),
        shiny::fileInput("file", "Select a CSV file", accept=c(".csv","text/csv")),
        shiny::uiOutput("column_ui"),
        shiny::tags$h4("3. Test settings"),
        shiny::uiOutput("gof_settings_ui"),
        shiny::selectInput("family", "Test statistic",
          choices=c("Pearson (X-squared)"="pearson",
                    "Log-likelihood ratio (G-squared)"="likelihood",
                    "Freeman-Tukey"="freeman-tukey"),
          selected="pearson"),
        shiny::conditionalPanel("input.type == 'continuous'",
          shiny::numericInput("nbins", "Number of bins", 7, min=2,step=1)),
        shiny::conditionalPanel("input.problem == '2sample'",
          shiny::selectInput("pmethod", "P-value method",
            c("Chi-square approximation"="chisq", "Permutation"="permutation")),
          shiny::conditionalPanel("input.pmethod == 'permutation'",
            shiny::numericInput("B", "Permutations", 999, min=1,step=1))
        ),
        shiny::actionButton("run", "Run chi-square test", class="btn-primary")
      )),
      shiny::mainPanel(
        shiny::uiOutput("example_ui"),
        shiny::tags$h4("Your uploaded data"),
        shiny::verbatimTextOutput("status"),
        shiny::tableOutput("preview"),
        shiny::tags$h4("Test results"),
        shiny::verbatimTextOutput("result")
      )
    )
  )
  server <- function(input, output, session) {
    d <- shiny::reactive(1L)
    example <- shiny::reactive({
      k <- d()
      v <- if (input$type=="continuous")
        matrix(c(1.2,2.4,1.8,3.1,2.7, 2.1,3.5,1.7,2.8,3.2,
                 4.2,3.1,2.6,4.5,3.8),nrow=5)
      else matrix(c(1,2,1,3,2, 2,1,3,2,1, 1,2,2,3,1),nrow=5)
      ans <- as.data.frame(v[,seq_len(k),drop=FALSE])
      names(ans) <- c("x","y","z")[seq_len(k)]
      if (input$problem=="2sample")
        ans <- data.frame(group=c("A","A","A","B","B"),ans,
                          check.names=FALSE)
      ans
    })
    wide_example <- shiny::reactive({
      k <- d()
      a <- example()
      if (k==1L) {
        v <- if (input$type=="continuous")
          data.frame(x=c(1.2,2.4,1.8,NA,NA),
                     y=c(2.1,3.5,1.7,2.8,3.2))
        else data.frame(x=c(1L,2L,1L,NA,NA),
                        y=c(2L,1L,3L,2L,1L))
      } else {
        v <- a[,setdiff(names(a),"group"),drop=FALSE]
        names(v) <- paste0("x",seq_len(k))
        other <- v
        names(other) <- paste0("y",seq_len(k))
        v <- cbind(v,other)
      }
      v
    })
    output$wide_example <- shiny::renderTable({
      z <- wide_example()
      if (input$type=="discrete")
        z[] <- lapply(z,function(col)
          if (is.numeric(col)) ifelse(is.na(col),"",as.character(as.integer(col))) else col)
      z
    },rownames=FALSE,na="",digits=2)
    output$example <- shiny::renderTable({
      z <- example()
      if (input$type=="discrete") {
        z[] <- lapply(z, function(col) {
          if (is.numeric(col)) as.character(as.integer(col)) else col
        })
      }
      z
    }, rownames=FALSE, digits=2)
    output$frequency_example <- shiny::renderTable(
      data.frame(vals_x=c(0,1,2,3,4),counts=c(12,25,31,19,8)),
      rownames=FALSE, digits=0)
    output$two_sample_frequency_example <- shiny::renderTable(
      data.frame(vals=c(0,1,2,3,4),
                 x=c(12,25,31,19,8),
                 y=c(15,22,28,24,11)),
      rownames=FALSE, digits=0)
    uploaded <- shiny::reactive({
      shiny::req(input$file)
      utils::read.csv(input$file$datapath,check.names=FALSE,
                      stringsAsFactors=FALSE)
    })
    output$example_ui <- shiny::renderUI({
      valid_upload <- !is.null(input$file) &&
        !inherits(tryCatch(uploaded(), error=function(e)e), "error")
      if (valid_upload) return(NULL)
      shiny::tagList(
        shiny::tags$h4("Example CSV layout"),
        shiny::tags$p("Use the first row for column names. Each subsequent row is an observation, or a value with its counts for frequency tables."),
        shiny::tableOutput("example"),
        if (input$problem=="2sample")
          shiny::tagList(
            shiny::tags$p("Alternatively, put the two samples in separate columns. Unequal sample sizes are allowed; leave unused cells blank."),
            shiny::tableOutput("wide_example")
          ),
        if (input$problem=="gof" && input$type=="discrete" && d()==1L)
          shiny::tagList(
            shiny::tags$p("Alternatively, upload a frequency table with these column names:"),
            shiny::tableOutput("frequency_example")
          ),
        if (input$problem=="2sample" && input$type=="discrete" && d()==1L)
          shiny::tagList(
            shiny::tags$p("Alternatively, upload a frequency table: vals lists the shared values, and x and y give the counts for each sample. Column names can differ; choose the columns on the left."),
            shiny::tableOutput("two_sample_frequency_example")
          )
      )
    })
    output$column_ui <- shiny::renderUI({
      if (is.null(input$file)) return(NULL)
      z <- tryCatch(uploaded(),error=function(e) NULL)
      if (is.null(z)) return(NULL)
      n <- names(z)
      k <- d()
      if (input$problem=="gof" && input$type=="discrete" && k==1L &&
          all(c("vals_x","counts") %in% n))
        return(shiny::tags$p("Frequency table detected: vals_x and counts."))
      if (input$problem=="2sample" && input$type=="discrete" && k==1L &&
          ncol(z)==3L && all(vapply(z,is.numeric,logical(1))) &&
          !"group" %in% n) {
        return(shiny::tagList(
          shiny::tags$p("Two-sample frequency table: select the shared values and the count columns for each sample."),
          shiny::selectInput("freq_vals","Shared values",choices=n,selected=n[1L]),
          shiny::selectInput("freq_x","First sample observation counts",choices=n,selected=n[2L]),
          shiny::selectInput("freq_y","Second sample observation counts",choices=n,selected=n[3L])
        ))
      }
      # Two-sample wide format: two numeric columns, optionally padded by
      # empty cells. Empty CSV column headings are also accepted.
      wide <- input$problem=="2sample" && ncol(z)==2L*k &&
        all(vapply(z,function(v) is.numeric(v) ||
          all(is.na(suppressWarnings(as.numeric(v[!is.na(v)])))),logical(1))) &&
        !any(vapply(z,function(v) !is.numeric(v) &&
          length(unique(stats::na.omit(v)))==2L,logical(1)))
      if (wide) return(shiny::tagList(
        shiny::tags$p("Two-column sample format detected (blank cells allowed)."),
        shiny::selectInput("wide_x","First sample columns",choices=n,
                           selected=n[seq_len(k)],multiple=TRUE),
        shiny::selectInput("wide_y","Second sample columns",choices=n,
                           selected=n[k+seq_len(k)],multiple=TRUE)
      ))
      group_default <- NULL
      if (input$problem=="2sample") {
        if ("group" %in% n) {
          group_default <- "group"
        } else {
          # A two-level nonnumeric column is the most likely group label.
          candidates <- n[vapply(z, function(v)
            !is.numeric(v) && !anyNA(v) && length(unique(v))==2L,
            logical(1))]
          if (length(candidates)) group_default <- candidates[1L]
          else if (ncol(z)==k+1L) group_default <- n[1L]
        }
      }
      available <- setdiff(n,group_default)
      numeric_columns <- available[vapply(z[available],is.numeric,logical(1))]
      defaults <- intersect(c("x","y","z")[seq_len(k)],numeric_columns)
      if (length(defaults)!=k)
        defaults <- head(numeric_columns,k)
      shiny::tagList(
        shiny::selectInput("columns","Observation columns",choices=available,
                          selected=defaults,multiple=TRUE),
        if (input$problem=="2sample")
          shiny::selectInput("group","Group column",choices=n,
                            selected=if (!is.null(group_default)) group_default else n[1L])
      )
    })
    output$status <- shiny::renderText({
      if (is.null(input$file)) return("No CSV file uploaded.")
      tryCatch({
        z <- uploaded()
        paste(nrow(z),"rows,",ncol(z),"columns.",
              if (input$problem=="2sample" && input$type=="discrete" &&
                  d()==1L && ncol(z)==3L &&
                  !is.null(input$freq_vals) && !is.null(input$freq_x) && !is.null(input$freq_y) &&
                  all(c(input$freq_x,input$freq_y) %in% names(z)))
                paste("Sample totals:",sum(z[[input$freq_x]]),"and",sum(z[[input$freq_y]]))
              else if (input$problem=="2sample" && !is.null(input$group) &&
                  input$group%in%names(z))
                paste("Group sizes:",
                  paste(names(table(z[[input$group]])),
                        as.integer(table(z[[input$group]])),collapse=", "))
              else "")
      },error=function(e) paste("CSV error:",conditionMessage(e)))
    })
    output$preview <- shiny::renderTable({
      shiny::req(input$file)
      utils::head(uploaded(),6L)
    },rownames=FALSE)
    specs <- list(
      normal=c(mean=0,sd=1), uniform=c(min=0,max=1),
      exponential=c(rate=1), gamma=c(shape=2,rate=1),
      lnorm=c(meanlog=0,sdlog=1), weibull=c(shape=2,scale=1),
      poisson=c(lambda=2), binom=c(size=10,prob=.5),
      nbinom=c(size=5,prob=.5))
    output$gof_settings_ui <- shiny::renderUI({
      if (!identical(input$problem, "gof")) return(NULL)
      shiny::tagList(
        shiny::uiOutput("distribution_ui"),
        shiny::radioButtons("fit", "Parameters",
          c("Specify parameters"="fixed",
            "Estimate by minimum chi-square"="estimate")),
        shiny::uiOutput("parameter_ui")
      )
    })
    output$distribution_ui <- shiny::renderUI({
      if (!identical(input$problem, "gof")) return(NULL)
      choices <- if (input$type=="continuous")
        c("Normal"="normal", "Uniform"="uniform",
          "Exponential"="exponential", "Gamma"="gamma",
          "Lognormal"="lnorm", "Weibull"="weibull",
          "Custom R function"="custom")
      else
        c("Poisson"="poisson", "Binomial"="binom",
          "Negative binomial"="nbinom", "Custom R function"="custom")
      selected <- if (!is.null(input$distribution) &&
                      input$distribution %in% unname(choices))
        input$distribution else unname(choices)[1L]
      shiny::selectInput("distribution", "Null distribution",
                         choices=choices, selected=selected)
    })
    output$parameter_ui <- shiny::renderUI({
      if (!identical(input$problem, "gof")) return(NULL)
      shiny::req(input$distribution, input$fit)
      if (input$distribution=="custom") {
        return(shiny::tagList(
          shiny::helpText("Define a CDF function. When estimating, use function(z, theta)."),
          shiny::textAreaInput("custom_code","R code for pnull",
                              value="", rows=4,
                              placeholder=if (input$fit=="estimate")
                                "function(z, theta) pnorm(z, theta[1], theta[2])"
                              else "function(z) pnorm(z)"),
          if (input$fit=="estimate")
            shiny::textInput("custom_start","pstart (comma-separated)",
                            "0, 1")
        ))
      }
      spec <- specs[[input$distribution]]
      # For fitted nulls, propose starts on the scale of the uploaded data.
      # The fields remain editable: user-specified pstart always takes precedence.
      if (identical(input$fit,"estimate") && !is.null(input$file)) {
        dat <- tryCatch(uploaded(),error=function(e) NULL)
        candidate <- if (!is.null(dat) && length(input$columns)==1L &&
                         input$columns %in% names(dat)) dat[[input$columns]] else NULL
        if (is.numeric(candidate)) {
          candidate <- candidate[is.finite(candidate)]
          if (length(candidate)>=2L) {
            mu <- mean(candidate); sig <- stats::sd(candidate)
            positive <- candidate[candidate>0]
            if (input$distribution=="normal" && is.finite(sig) && sig>0)
              spec <- c(mean=mu,sd=sig)
            if (input$distribution=="exponential" && all(candidate>=0) && mu>0)
              spec <- c(rate=1/mu)
            if (input$distribution=="poisson" && mu>0)
              spec <- c(lambda=mu)
            if (input$distribution=="lnorm" && length(positive)==length(candidate) &&
                stats::sd(log(positive))>0)
              spec <- c(meanlog=mean(log(positive)),sdlog=stats::sd(log(positive)))
            if (input$distribution=="gamma" && length(positive)==length(candidate) &&
                is.finite(sig) && sig>0)
              spec <- c(shape=(mu/sig)^2,rate=mu/sig^2)
            if (input$distribution=="weibull" && length(positive)==length(candidate) &&
                mu>0) spec <- c(shape=2,scale=mu)
          }
        }
      }
      shiny::tagList(
        shiny::helpText(if (input$fit=="estimate")
          "Enter starting values (pstart) for minimum chi-square estimation."
          else "Enter the null distribution's fixed parameter values."),
        lapply(seq_along(spec),function(i) {
          shiny::numericInput(paste0("param_",i),
            paste0(names(spec)[i],if (input$fit=="estimate")
              " starting value" else " value"),unname(spec[i]))
        })
      )
    })
    output$result <- shiny::renderPrint({
      shiny::req(input$run)
      ans <- result()
      if (inherits(ans,"error")) cat("Cannot run test:",conditionMessage(ans),"\n")
      else {
        # The summary already rounds statistics, p-values and fitted
        # parameters to four significant digits.
        lines <- utils::capture.output(summary(ans))
        cat(paste(lines,collapse="\n"),"\n",sep="")
      }
    })
    result <- shiny::eventReactive(input$run,{
      tryCatch({
        z <- uploaded()
        k <- d()
        frequency <- input$problem=="gof" && input$type=="discrete" &&
          k==1L && all(c("vals_x","counts") %in% names(z))
        if (frequency) {
          values <- z[["vals_x"]]
          counts <- z[["counts"]]
          if (!is.numeric(values) || any(!is.finite(values)) ||
              !is.numeric(counts) || any(!is.finite(counts)) ||
              any(counts < 0 | counts != floor(counts)) ||
              !any(counts > 0))
            stop("vals_x must be finite numeric values and counts must be nonnegative integers with a positive total.")
          x <- rep(values, times=counts)
        }
        two_frequency <- input$problem=="2sample" && input$type=="discrete" &&
          k==1L && ncol(z)==3L &&
          all(vapply(z,is.numeric,logical(1))) &&
          !"group" %in% names(z)
        if (two_frequency) {
          if (is.null(input$freq_vals) || is.null(input$freq_x) ||
              is.null(input$freq_y) ||
              anyDuplicated(c(input$freq_vals,input$freq_x,input$freq_y)) ||
              !all(c(input$freq_vals,input$freq_x,input$freq_y) %in% names(z)))
            stop("Select three different columns for values and sample counts.")
          values <- z[[input$freq_vals]]
          counts_x <- z[[input$freq_x]]
          counts_y <- z[[input$freq_y]]
          if (!is.numeric(values) || any(!is.finite(values)) ||
              any(values != floor(values)) || anyDuplicated(values) ||
              !is.numeric(counts_x) || !is.numeric(counts_y) ||
              any(!is.finite(counts_x)) || any(!is.finite(counts_y)) ||
              any(counts_x < 0 | counts_x != floor(counts_x)) ||
              any(counts_y < 0 | counts_y != floor(counts_y)) ||
              !any(counts_x > 0) || !any(counts_y > 0))
            stop("Shared values must be distinct finite integers; both count columns must contain nonnegative integer counts with positive totals.")
          x <- rep(values, times=counts_x)
          y <- rep(values, times=counts_y)
        }
        wide <- !two_frequency && input$problem=="2sample" && ncol(z)==2L*k &&
          all(vapply(z,function(v) is.numeric(v) ||
            all(is.na(suppressWarnings(as.numeric(v[!is.na(v)])))),logical(1))) &&
          !any(vapply(z,function(v) !is.numeric(v) &&
            length(unique(stats::na.omit(v)))==2L,logical(1)))
        if (wide) {
          cx <- input$wide_x
          cy <- input$wide_y
          if (length(cx)!=k || length(cy)!=k ||
              anyDuplicated(c(cx,cy)))
            stop("Select distinct columns for both samples.")
          extract <- function(columns) {
            a <- z[,columns,drop=FALSE]
            a[] <- lapply(a,as.numeric)
            if (any(vapply(a,function(v) any(!is.finite(v[!is.na(v)])),logical(1))))
              stop("Sample columns must contain finite numeric values or blank cells.")
            if (k==1L) return(a[[1L]][!is.na(a[[1L]])])
            if (any(rowSums(is.na(a))>0L & rowSums(is.na(a))<k))
              stop("For multidimensional data, leave all coordinates blank for an unused row.")
            as.matrix(a[stats::complete.cases(a),,drop=FALSE])
          }
          x <- extract(cx)
          y <- extract(cy)
          if (!length(x) || !length(y)) stop("Both samples must contain data.")
        }
        cols <- input$columns
        if (!wide && !frequency && !two_frequency && (length(cols)!=k || anyDuplicated(cols)))
          stop("Select exactly ",k," distinct observation columns.")
        if (!frequency && !wide && !two_frequency) {
          vals <- z[,cols,drop=FALSE]
          for (j in seq_len(k)) {
            if (!is.numeric(vals[[j]]) || any(!is.finite(vals[[j]])))
              stop("Observation column '",cols[j],
                   "' must contain only finite numeric values.")
          }
          x <- if (k==1L) vals[[1L]] else as.matrix(vals)
        }
        args <- list(family=input$family, type=input$type,dimension=if (k==1L) "1D" else "MD",
                     problem=input$problem)
        if (input$type=="continuous") {
          if (length(input$nbins)!=1L || !is.finite(input$nbins) ||
              input$nbins<2 || input$nbins!=floor(input$nbins))
            stop("Number of bins must be an integer of at least 2.")
          args$nbins <- as.integer(input$nbins)
        }
        if (input$problem=="2sample") {
          if (wide || two_frequency) {
            args$x <- x
            args$y <- y
          } else {
          if (is.null(input$group) || input$group%in%cols)
            stop("Select a separate group column.")
          groups <- unique(z[[input$group]])
          if (length(groups)!=2L || anyNA(groups))
            stop("Group column must contain exactly two nonmissing groups.")
          a <- z[[input$group]]==groups[1L]
          args$x <- if (k==1L) x[a] else x[a,,drop=FALSE]
          args$y <- if (k==1L) x[!a] else x[!a,,drop=FALSE]
          }
          args$p_method <- input$pmethod
          if (input$pmethod=="permutation") args$B <- as.integer(input$B)
        } else {
          args$x <- x
          if (input$distribution=="custom") {
            # This is intentionally an advanced local-code feature, not a sandbox.
            if (!nzchar(trimws(input$custom_code)))
              stop("Enter an R function for pnull; the gray text is an example only.")
            pfun <- eval(parse(text=input$custom_code),
                         envir=new.env(parent=globalenv()))
            if (!is.function(pfun)) stop("Custom code must evaluate to a function.")
            if (input$fit=="estimate") {
              start <- scan(text=input$custom_start,what=numeric(),
                            sep=",",quiet=TRUE)
            }
          } else {
            spec <- specs[[input$distribution]]
            pars <- vapply(seq_along(spec),function(i)
              input[[paste0("param_",i)]],numeric(1))
            names(pars) <- names(spec)
            if (any(!is.finite(pars))) stop("All parameters must be finite.")
            dist <- input$distribution
            cdf_name <- switch(dist,
              normal="pnorm", uniform="punif", exponential="pexp",
              gamma="pgamma", lnorm="plnorm", weibull="pweibull",
              poisson="ppois", binom="pbinom", nbinom="pnbinom")
            cdf <- get(cdf_name,envir=asNamespace("stats"))
            pfun <- local({
              f <- cdf; nm <- names(spec); dimension <- k
              function(z,theta) {
                p <- as.list(stats::setNames(theta,nm))
                if (dimension==1L) return(do.call(f,c(list(q=z),p)))
                prod(vapply(z,function(a)
                  do.call(f,c(list(q=a),p)),numeric(1)))
              }
            })
            if (input$fit=="estimate") start <- unname(pars)
          }
          if (input$fit=="estimate") {
            if (!is.numeric(start) || !length(start) ||
                any(!is.finite(start)))
              stop("Supply finite numeric pstart values.")
            args$phat <- local({s <- start; function(z) s})
          }
          # All GOF implementations accept a parameterized pnull when fitting.
          if (input$fit=="fixed") {
            if (input$distribution=="custom") {
              args$pnull <- pfun
            } else {
              fixed <- pars
              args$pnull <- local({
                f <- pfun; theta <- fixed
                function(z) f(z,theta)
              })
            }
          } else args$pnull <- pfun
        }
        do.call(RChiSquare::chi_test,args)
      },error=function(e)e)
    })
  }
  app <- shiny::shinyApp(ui,server)
  shiny::runApp(app)
  invisible(app)
}
