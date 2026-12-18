# LUAD tumor vs. normal explorer (reads results/luad.sqlite)
# Run from repo root: Rscript -e 'shiny::runApp("app", port = 3838, launch.browser = FALSE)'
library(shiny)
library(DBI)
library(RSQLite)
library(ggplot2)

db_path <- if (file.exists("results/luad.sqlite")) "results/luad.sqlite" else "../results/luad.sqlite"
con <- dbConnect(SQLite(), db_path)
onStop(function() dbDisconnect(con))

has <- function(t) t %in% dbListTables(con)
sci <- function(x) formatC(x, format = "e", digits = 2)   # p-values as 1.23e-45
expr_genes <- if (has("expression")) dbGetQuery(con, "SELECT DISTINCT gene_name FROM expression ORDER BY gene_name")$gene_name else character()
default_gene <- if ("FAM83A" %in% expr_genes) "FAM83A" else if (length(expr_genes)) expr_genes[1] else NULL

ui <- fluidPage(
  titlePanel("TCGA-LUAD: tumor vs. matched normal"),
  sidebarLayout(
    sidebarPanel(width = 3,
      sliderInput("fdr", "FDR cutoff", min = 0.001, max = 0.1, value = 0.05, step = 0.001),
      sliderInput("lfc", "|log2 fold change| >", min = 0, max = 5, value = 1, step = 0.25),
      selectizeInput("gene", "Gene (top 500 DE genes)", choices = expr_genes, selected = default_gene),
      helpText("58 matched tumor/normal pairs, paired DESeq2. Survival: Cox models across 504 primary tumors.")
    ),
    mainPanel(width = 9,
      tabsetPanel(
        tabPanel("Differential expression",
                 textOutput("n_sig"), plotOutput("volcano", height = 420),
                 tableOutput("de_table")),
        tabPanel("Gene view", plotOutput("paired", height = 420), tableOutput("gene_stats")),
        tabPanel("Pathways", tableOutput("gsea")),
        tabPanel("Survival", tableOutput("surv"))
      )
    )
  )
)

server <- function(input, output, session) {
  de <- reactive({
    dbGetQuery(con, "SELECT gene_name, baseMean, log2FC, padj FROM de_results WHERE padj IS NOT NULL")
  })

  output$n_sig <- renderText({
    n <- dbGetQuery(con, "SELECT COUNT(*) n FROM de_results WHERE padj < ? AND ABS(log2FC) > ?",
                    params = list(input$fdr, input$lfc))$n
    paste(n, "genes pass the current cutoffs (top 100 shown below; black dot = selected gene)")
  })

  output$volcano <- renderPlot({
    d <- de()
    d$sig <- d$padj < input$fdr & abs(d$log2FC) > input$lfc
    ggplot(d, aes(log2FC, -log10(pmax(padj, 1e-300)), color = sig)) +
      geom_point(size = .6, alpha = .6) +
      scale_color_manual(values = c(`FALSE` = "grey70", `TRUE` = "#c0392b"), guide = "none") +
      geom_point(data = subset(d, gene_name == input$gene), color = "black", size = 3) +
      labs(y = "-log10(FDR)") +
      theme_bw()
  })

  output$de_table <- renderTable({
    d <- dbGetQuery(con,
      "SELECT gene_name, ROUND(log2FC, 2) AS log2FC, padj AS FDR
       FROM de_results WHERE padj < ? AND ABS(log2FC) > ?
       ORDER BY padj LIMIT 100",
      params = list(input$fdr, input$lfc))
    d$FDR <- sci(d$FDR)
    d
  })

  output$paired <- renderPlot({
    req(input$gene)
    d <- dbGetQuery(con, "SELECT patient, condition, vst FROM expression WHERE gene_name = ?",
                    params = list(input$gene))
    d$condition <- factor(d$condition, c("Normal", "Tumor"))
    ggplot(d, aes(condition, vst)) +
      geom_line(aes(group = patient), color = "grey75") +
      geom_boxplot(aes(fill = condition), width = .35, alpha = .6, outlier.shape = NA) +
      geom_point(size = 1) +
      scale_fill_manual(values = c(Normal = "#2c6fbb", Tumor = "#c0392b"), guide = "none") +
      labs(y = "VST expression", x = NULL, title = paste(input$gene, "— lines join the same patient")) +
      theme_bw(base_size = 14)
  })

  output$gene_stats <- renderTable({
    req(input$gene)
    d <- dbGetQuery(con, "SELECT gene_name, gene_id, ROUND(baseMean, 1) AS baseMean,
                                 ROUND(log2FC, 2) AS log2FC, padj AS FDR
                          FROM de_results WHERE gene_name = ?",
                    params = list(input$gene))
    d$FDR <- sci(d$FDR)
    d
  })

  output$gsea <- renderTable({
    if (!has("gsea_hallmarks")) return(NULL)
    d <- dbGetQuery(con, "SELECT pathway, ROUND(NES, 2) AS NES, padj AS FDR, size
                          FROM gsea_hallmarks ORDER BY padj")
    d$FDR <- sci(d$FDR)
    d
  })

  output$surv <- renderTable({
    if (!has("survival_cox")) return(NULL)
    d <- dbGetQuery(con, "SELECT gene_name, ROUND(HR, 2) AS HR, ROUND(HR_low, 2) AS HR_low,
                                 ROUND(HR_high, 2) AS HR_high, fdr AS FDR,
                                 ROUND(HR_adj, 2) AS HR_age_stage, fdr_adj_model AS FDR_age_stage
                          FROM survival_cox ORDER BY p")
    d$FDR <- sci(d$FDR); d$FDR_age_stage <- sci(d$FDR_age_stage)
    d
  })
}

shinyApp(ui, server)
