# Make sure BiocManager is used for Bioconductor repos
options(repos = BiocManager::repositories())

library(shiny)
library(shinydashboard)
library(DT)
library(tidyverse)
library(ComplexHeatmap)
library(InteractiveComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(org.Hs.eg.db)
library(msigdbr)
library(plotly)
library(ggtext)
library(shinyjs)
library(ggh4x)
library(ggbeeswarm)
library(ggpubr)
library(scales)

# Define the boxplot function
generate_boxplot <- function(data_boxplot, selected_gene, deseq2_pvals) {
  plot <- data_boxplot %>%
    ggplot(aes(x = group_treatment, y = expression)) +
    #geom_boxplot() +
    stat_summary(aes(color = group),
                 fun = "median",
                 geom = "crossbar",
                 width = 0.6,
                 linewidth = 0.3,
                 show.legend = FALSE) +
    geom_beeswarm(aes(fill = group),
                  shape = 21,
                  color = "black",
                  size = 4,
                  alpha = 0.7) +
    geom_errorbar(aes(color = group),
                  stat = "summary",
                  fun.min = function(z) {quantile(z, 0.25)},
                  fun.max = function(z) {quantile(z, 0.75)},
                  fun = median,
                  linewidth = 0.8,
                  width = 0.3) +
    stat_pvalue_manual(deseq2_pvals,
                       label = "p.adj.signif",
                       inherit.aes = FALSE,
                       tip.length = 0.02,
                       step.increase = 0.15,
                       hide.ns = TRUE,
                       label.size = 9,
                       size = 0.65,
                       vjust = 0.3) +
    guides(x = "axis_nested") +
    scale_y_continuous(breaks = breaks_pretty()) +
    #scale_y_continuous(breaks = function(x) unique(floor(pretty(seq(min(x), (max(x) + 1) * 1.1))))) +
    #scale_y_continuous(breaks = scales::breaks_extended(n = 10),
    #label = scales::label_number(accuracy = 1)) +
    #scale_y_continuous(limits = c(y_min, y_max), breaks = seq(ceiling(y_min), y_max, by = 2)) +  # Set tick frequency to 2
    labs(title = selected_gene, # change to selected_gene
         x = NULL,
         y = expression("expression (" * log[2] * ")")) +
    # geom_pwc(method = "wilcox_test",
    #          label = "p.adj.signif",
    #          step.increase = 0.15,
    #          tip.length = 0.02,
    #          hide.ns = TRUE,
    #          label.size = 9,
    #          size = 0.65,
    #          vjust = 0.3,
    #          #fontface = "bold"
    #          ) +
    scale_color_manual(values = c("Healthy" = "#C02D45", "COPD" = "#4DACD6")) +
    scale_fill_manual(values = c("Healthy" = "#C02D45", "COPD" = "#4DACD6")) +
    #coord_fixed(ratio = 0.9) +
    theme(panel.background = element_blank(),
          panel.border = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          plot.title = element_text(size = 18, hjust = 0.5, vjust = 1.5),
          axis.title = element_text(size = 16),
          axis.line = element_line(colour = "black", linewidth = 0.6),
          axis.text = element_text(size = 16, color = "black"),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.ticks.y = element_line(linewidth = 0.6),
          axis.title.y = element_text(margin = margin(r = 7)),
          ggh4x.axis.nestline = element_blank(),
          ggh4x.axis.nesttext.x = element_text(colour = "black", margin = margin(t = 3)),
          legend.position = "right",
          legend.text = element_text(size = 16),   # Change legend text size
          legend.title = element_blank(),
          legend.margin = margin(0, 0, 0, 0),
          legend.box.margin = margin(-10, -10, -10, -10),
          plot.margin = margin(5, 15, 5, 5))
  
  print(plot)
}

# Define the heatmap function
generate_heatmap <- function(subset_genes_matrix) {
  # Create column annotations
  col_ha <- HeatmapAnnotation(
    bar = anno_text(colnames(subset_genes_matrix),
                    gp = gpar(fontsize = 14, fontface = "bold"),
                    rot = 0,
                    just = "center"),
    annotation_height = unit(3.5, "mm")  # Add extra height to provide space
  )
  
  palette <- colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(100)
  
  # Heatmap
  ht_group <- Heatmap(subset_genes_matrix,
                      name = "log2FC",
                      column_title = NULL,
                      row_title = NULL,
                      row_km = 4,
                      rect_gp = gpar(col = "black", lwd = 0.1),
                      show_row_dend = FALSE,
                      cluster_columns = FALSE,
                      show_column_dend = FALSE,
                      show_column_names = FALSE,
                      show_row_names = TRUE,
                      row_dend_reorder = TRUE, # to reorder the rows according to the level of expression
                      col = palette,
                      column_split = factor(colnames(subset_genes_matrix), levels = colnames(subset_genes_matrix)), # this allows for splitting the columns (as for column_km) but based on categorical data, like factors levels in the metadata group column
                      row_gap = unit(2, "mm"), # this can control the gap between the slices. If using c(), it can be set different for each slice (see below)
                      column_gap = unit(2, "mm"),
                      top_annotation = col_ha
  )
  
  ht_group <- draw(ht_group, padding = unit(c(3, 3, 4, 2), "mm"))
  
  return(ht_group)
}

### Get msigdb data for the drawing of heatmaps
all_pathways <- msigdbr()

### Load the heatmap data
hmap_data <- read_csv("df_vst_grouped_center.csv", show_col_types = FALSE) %>%
  column_to_rownames("gene") %>%
  rename_with(~ str_replace_all(., c("_control" = " control", "_acti" = " activated", "_inhi" = " inhibited"))) %>% 
  dplyr::select(`Healthy control`, `COPD control`, `Healthy activated`, `COPD activated`, `Healthy inhibited`, `COPD inhibited`)

### Load the boxplot data
boxplot_data <- read_csv("df_vst_boxplot.csv", show_col_types = FALSE) %>%
  mutate(treatment = str_replace_all(treatment, c("acti" = "activated", "inhi" = "inhibited")),
         group_treatment = interaction(group, treatment, sep = "."),
         group_treatment = fct_relevel(group_treatment, "Healthy.control", "COPD.control", "Healthy.activated", "COPD.activated", "Healthy.inhibited", "COPD.inhibited"),
         group = fct_relevel(group, "Healthy", "COPD"))

DESeq2_results_separated <- read_csv("DESeq2_results.csv", show_col_types = FALSE) %>%
  separate(contrasts, into = c("group1", "group2"), sep = "_vs_") %>% 
  mutate(group1 = recode(group1,
                         "Healthy_control" = "Healthy.control",
                         "Healthy_acti" = "Healthy.activated",
                         "Healthy_inhi" = "Healthy.inhibited",
                         "COPD_control" = "COPD.control",
                         "COPD_acti" = "COPD.activated",
                         "COPD_inhi" = "COPD.inhibited"),
         group2 = recode(group2,
                         "Healthy_control" = "Healthy.control",
                         "Healthy_acti" = "Healthy.activated",
                         "Healthy_inhi" = "Healthy.inhibited",
                         "COPD_control" = "COPD.control",
                         "COPD_acti" = "COPD.activated",
                         "COPD_inhi" = "COPD.inhibited"),
         p.adj.signif = case_when(p.adj < 0.001 ~ "***",
                                  p.adj < 0.01  ~ "**",
                                  p.adj < 0.05  ~ "*",
                                  TRUE        ~ "ns" ))

boxplot_data_yposition <- boxplot_data %>%
  group_by(gene) %>%
  summarize(y.position = max(expression, na.rm = TRUE) + 0.4)

DESeq2_results_separated_yposition <- DESeq2_results_separated %>%
  left_join(boxplot_data_yposition, by = "gene")

### Load the contrast data for the volcano
volcano_data <- read_csv("DESeq2_results.csv", show_col_types = FALSE) %>%
  mutate(contrasts = str_replace_all(contrasts, c("acti" = "activated", "inhi" = "inhibited")),
         contrasts = str_replace_all(contrasts, "_", " "))

### UI
ui <- dashboardPage(
  dashboardHeader(title = "YAP app"),
  dashboardSidebar(
    #collapsed = TRUE,
    sidebarMenu(
      menuItem("DEG data - Table", tabName = "deg_data", icon = icon("table")),
      menuItem("Multi-gene query", tabName = "multi_gene", icon = icon("fas fa-dna")),
      menuItem("Volcano plot", tabName = "volcano", icon = icon("volcano")),
      menuItem("Heatmaps of pathways", tabName = "select_pathway", icon = icon("search"))
    )
  ),
  dashboardBody(
    useShinyjs(), # Initialize shinyjs
    tabItems(
      tabItem(tabName = "deg_data",
              fluidRow(
                box(
                  title = "Group comparison",
                  width = 6,
                  selectizeInput("contrast_deg_table", label = NULL, choices = NULL, multiple = FALSE)
                ),
                box(
                  title = "Table of all the DEGs",
                  status = "primary",
                  solidHeader = TRUE,
                  width = 12,
                  DTOutput("deg_table")
                )
              )
      ),
      tabItem(tabName = "multi_gene",
              fluidRow(
                box(
                  title = NULL,
                  status = "primary",
                  width = 6,
                  fluidRow(
                    column(width = 12,
                           selectizeInput("selectedGene_boxplot_full_gene1", "Select Gene", choices = NULL),
                           uiOutput("open_gene_cards_full_gene1"),
                           plotOutput("geneBoxplot_full_gene1", height = "450px")
                    )
                  )
                ),
                box(
                  title = NULL,
                  status = "primary",
                  width = 6,
                  fluidRow(
                    column(width = 12,
                           selectizeInput("selectedGene_boxplot_full_gene2", "Select Gene", choices = NULL),
                           uiOutput("open_gene_cards_full_gene2"),
                           plotOutput("geneBoxplot_full_gene2", height = "450px")
                    )
                  )
                ),
                box(
                  title = NULL,
                  status = "primary",
                  width = 6,
                  fluidRow(
                    column(width = 12,
                           selectizeInput("selectedGene_boxplot_full_gene3", "Select Gene", choices = NULL),
                           uiOutput("open_gene_cards_full_gene3"),
                           plotOutput("geneBoxplot_full_gene3", height = "450px")
                    )
                  )
                ),
                box(
                  title = NULL,
                  status = "primary",
                  width = 6,
                  fluidRow(
                    column(width = 12,
                           selectizeInput("selectedGene_boxplot_full_gene4", "Select Gene", choices = NULL),
                           uiOutput("open_gene_cards_full_gene4"),
                           plotOutput("geneBoxplot_full_gene4", height = "450px")
                    )
                  )
                )
              )
      ),
      tabItem(tabName = "volcano",
              fluidRow(
                box(
                  title = "Group comparison",
                  width = 4,
                  selectizeInput("contrast", label = NULL, choices = NULL, multiple = FALSE)
                ),
                box(
                  title = "Statistical parameter",
                  width = 4,
                  selectInput("metric", label = NULL, choices = c("FDR" = "p.adj", "p-value" = "p.val"), selected = "p.adj")
                ),
                box(
                  title = "Highlight genes in the plot",
                  width = 4,
                  selectizeInput("selectedGene", label = NULL, choices = NULL, multiple = TRUE)
                ),
                box(
                  title = "Absolute log2FC limits",
                  width = 6,
                  sliderInput("log2fc",
                              label = NULL,
                              min = 0,
                              max = 2,
                              value = 0.6,
                              step = 0.1)
                ),
                box(
                  title = "Choose FDR/p-value",
                  width = 6,
                  sliderInput("slider", label = NULL, 0, 1, 0.05)
                ),
                box(
                  title = "Volcano Plot",
                  status = "primary",
                  width = 12,
                  plotlyOutput("volcano_plot"),
                  tags$a(id = "gene_card_link", href = "", target = "_blank", style = "display:none;")
                )
              )
      ),
      tabItem(tabName = "select_pathway",
              fluidRow(
                box(
                  title = "Search for a pathway",
                  width = 7,
                  selectizeInput("pathwayInput", "", choices = NULL, multiple = FALSE, options = list(placeholder = "Search for a pathway"))
                ),
                box(
                  title = "Genes in pathway",
                  width = 3,
                  selectizeInput("selectedGenes_pathway", "", choices = NULL, multiple = TRUE, options = list(placeholder = "Select gene(s) in the pathway"))
                ),
                box(
                  title = "Run heatmap",
                  width = 2,
                  actionButton("show_heatmap", "Show heatmap")
                ),
                box(
                  title = "Heatmap of the selected pathway/gene set",
                  status = "primary",
                  width = 10,
                  originalHeatmapOutput("ht", title = NULL, width = 800, height = 600)
                )
              ),
              tags$style("
                  .content-wrapper, .right-side {
                      overflow-x: auto;
                  }
                  .content {
                      min-width:100%;
                      box-sizing: border-box; /* Ensure padding and border are included in the width */
                  }
              "),
              fluidRow(
                box(
                  title = "Gene Boxplot Visualization",
                  status = "primary",
                  width = 6,
                  fluidRow(
                    column(width = 12,
                           selectizeInput("selectedGene_boxplot", "Select Gene", choices = NULL),
                           uiOutput("open_gene_cards"),
                           plotOutput("geneBoxplot", height = "450px")
                    )
                  )
                ),
                box(
                  title = "Subheatmap",
                  status = "primary",
                  width = 6,
                  subHeatmapOutput("ht", title = NULL, width = 450, height = 500)
                )
              )
      )
    )
  )
)

server <- function(input, output, session) {
  
  ### DEG data table
  deg_table_data <- reactive({
    volcano_data %>% 
      dplyr::rename(log2FC = diff)
  })
  
  observe({
    updateSelectizeInput(session, "contrast_deg_table", choices = sort(unique(deg_table_data()$contrasts)), server = TRUE)
  })
  
  # Render the DataTable in the raw data tab
  output$deg_table <- renderDT({
    # 1. Get the contrast to filter for
    contrast_table <- input$contrast_deg_table
    # 2. Get (or create) your data
    df <- deg_table_data()
    # 3. Filter the contrast
    df <- df %>%
      filter(contrasts == contrast_table)
    # 4. For each gene, create a clickable link that opens the GeneCards page
    df$gene <- sprintf(
      "<a href='https://www.genecards.org/cgi-bin/carddisp.pl?gene=%s' target='_blank'>%s</a>",
      df$gene,
      df$gene
    )
    # 5. Render the table with escape=FALSE so the HTML isn’t escaped
    datatable(
      df,
      escape = FALSE, # Let the HTML <a> tags remain clickable
      rownames = FALSE,
      options = list(
        pageLength = 20,
        autoWidth = TRUE,
        searchHighlight = TRUE,
        order = list(list(4, "asc")))  # you can customize DataTable options
    )
  })
  
  ### Multi query
  # Get the data inside the server
  real_boxplot_data <- reactive({
    boxplot_data
  })
  
  # Get all the selectize options in the search bar
  observe({
    updateSelectizeInput(session, "selectedGene_boxplot_full_gene1", choices = real_boxplot_data()$gene, server = TRUE)
  })
  
  observe({
    updateSelectizeInput(session, "selectedGene_boxplot_full_gene2", choices = real_boxplot_data()$gene, server = TRUE)
  })
  
  observe({
    updateSelectizeInput(session, "selectedGene_boxplot_full_gene3", choices = real_boxplot_data()$gene, server = TRUE)
  })
  
  observe({
    updateSelectizeInput(session, "selectedGene_boxplot_full_gene4", choices = real_boxplot_data()$gene, server = TRUE)
  })
  
  # Filter for the genes
  filtered_data_full_gene1 <- reactive({
    req(input$selectedGene_boxplot_full_gene1)
    real_boxplot_data() %>%
      filter(gene == input$selectedGene_boxplot_full_gene1)
  })
  
  filtered_data_full_gene2 <- reactive({
    req(input$selectedGene_boxplot_full_gene2)
    real_boxplot_data() %>%
      filter(gene == input$selectedGene_boxplot_full_gene2)
  })
  
  filtered_data_full_gene3 <- reactive({
    req(input$selectedGene_boxplot_full_gene3)
    real_boxplot_data() %>%
      filter(gene == input$selectedGene_boxplot_full_gene3)
  })
  
  filtered_data_full_gene4 <- reactive({
    req(input$selectedGene_boxplot_full_gene4)
    real_boxplot_data() %>%
      filter(gene == input$selectedGene_boxplot_full_gene4)
  })
  
  #Filter the DESeq2 pvalues for those genes
  deseq2_pvals_filtered_gene1 <- reactive({
    req(input$selectedGene_boxplot_full_gene1)
    DESeq2_results_separated_yposition %>%
      filter(gene == input$selectedGene_boxplot_full_gene1)
  })
  
  deseq2_pvals_filtered_gene2 <- reactive({
    req(input$selectedGene_boxplot_full_gene2)
    DESeq2_results_separated_yposition %>%
      filter(gene == input$selectedGene_boxplot_full_gene2)
  })
  
  deseq2_pvals_filtered_gene3 <- reactive({
    req(input$selectedGene_boxplot_full_gene3)
    DESeq2_results_separated_yposition %>%
      filter(gene == input$selectedGene_boxplot_full_gene3)
  })
  
  deseq2_pvals_filtered_gene4 <- reactive({
    req(input$selectedGene_boxplot_full_gene4)
    DESeq2_results_separated_yposition %>%
      filter(gene == input$selectedGene_boxplot_full_gene4)
  })
  
  # Generate the boxplots
  output$geneBoxplot_full_gene1 <- renderPlot({
    req(c(filtered_data_full_gene1(), deseq2_pvals_filtered_gene1(), input$selectedGene_boxplot_full_gene1))
    boxplot_data_full_gene1 <- filtered_data_full_gene1()
    selected_gene_full_gene1 <- input$selectedGene_boxplot_full_gene1
    
    generate_boxplot(boxplot_data_full_gene1, selected_gene_full_gene1, deseq2_pvals_filtered_gene1())
  })
  
  output$geneBoxplot_full_gene2 <- renderPlot({
    req(c(filtered_data_full_gene2(), input$selectedGene_boxplot_full_gene2, deseq2_pvals_filtered_gene2()))
    boxplot_data_full_gene2 <- filtered_data_full_gene2()
    selected_gene_full_gene2 <- input$selectedGene_boxplot_full_gene2
    
    generate_boxplot(boxplot_data_full_gene2, selected_gene_full_gene2, deseq2_pvals_filtered_gene2())
  })
  
  output$geneBoxplot_full_gene3 <- renderPlot({
    req(c(filtered_data_full_gene3(), input$selectedGene_boxplot_full_gene3, deseq2_pvals_filtered_gene3()))
    boxplot_data_full_gene3 <- filtered_data_full_gene3()
    selected_gene_full_gene3 <- input$selectedGene_boxplot_full_gene3
    
    generate_boxplot(boxplot_data_full_gene3, selected_gene_full_gene3, deseq2_pvals_filtered_gene3())
  })
  
  output$geneBoxplot_full_gene4 <- renderPlot({
    req(c(filtered_data_full_gene4(), input$selectedGene_boxplot_full_gene4, deseq2_pvals_filtered_gene4()))
    boxplot_data_full_gene4 <- filtered_data_full_gene4()
    selected_gene_full_gene4 <- input$selectedGene_boxplot_full_gene4
    
    generate_boxplot(boxplot_data_full_gene4, selected_gene_full_gene4, deseq2_pvals_filtered_gene4())
  })
  
  # Include the calls to search the genes in genecards
  output$open_gene_cards_full_gene1 <- renderUI({
    shiny::a(
      h4(icon('fas fa-dna'),
         paste0("Gene card: ", input$selectedGene_boxplot_full_gene1),
         class = "btn btn-default action-button",
         style = "fontweight:600"),
      target = "_blank",
      href = paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=", input$selectedGene_boxplot_full_gene1)
    )
  })
  
  output$open_gene_cards_full_gene2 <- renderUI({
    shiny::a(
      h4(icon('fas fa-dna'),
         paste0("Gene card: ", input$selectedGene_boxplot_full_gene2),
         class = "btn btn-default action-button",
         style = "fontweight:600"),
      target = "_blank",
      href = paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=", input$selectedGene_boxplot_full_gene2)
    )
  })
  
  output$open_gene_cards_full_gene3 <- renderUI({
    shiny::a(
      h4(icon('fas fa-dna'),
         paste0("Gene card: ", input$selectedGene_boxplot_full_gene3),
         class = "btn btn-default action-button",
         style = "fontweight:600"),
      target = "_blank",
      href = paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=", input$selectedGene_boxplot_full_gene3)
    )
  })
  
  output$open_gene_cards_full_gene4 <- renderUI({
    shiny::a(
      h4(icon('fas fa-dna'),
         paste0("Gene card: ", input$selectedGene_boxplot_full_gene4),
         class = "btn btn-default action-button",
         style = "fontweight:600"),
      target = "_blank",
      href = paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=", input$selectedGene_boxplot_full_gene4)
    )
  })
  
  ### Volcano plot
  observe({
    updateSelectizeInput(session, "contrast", choices = sort(unique(volcano_data$contrasts)), server = TRUE)
  })
  
  observe({
    updateSelectizeInput(session, "selectedGene", choices = unique(volcano_data$gene), server = TRUE)
  })
  
  output$volcano_plot <- renderPlotly({
    metric <- input$metric
    significance <- input$slider
    contrast <- input$contrast
    foldchange <- input$log2fc
    
    data_to_plot <- volcano_data %>%
      mutate(group = case_when(diff < -foldchange & .data[[metric]] <= significance ~ "Downregulated",
                               diff > foldchange & .data[[metric]] <= significance ~ "Upregulated",
                               diff > -foldchange & diff < foldchange & .data[[metric]] <= significance ~ "Slightly changed",
                               TRUE ~ "Not significant")) %>%
      filter(contrasts == contrast) %>%
      # Add counts within the mutation step
      group_by(group) %>%
      mutate(group_with_count = paste0(group, " (", n(), ")")) %>%
      ungroup()
    
    custom_colors <- c("Downregulated" = "blue", "Upregulated" = "red", "Slightly changed" = "green", "Not significant" = "grey")  # Add more as needed
    
    p <- plot_ly(data_to_plot, x = ~diff, y = ~-log10(.data[[metric]]),
                 #split = ~group_with_count,
                 text = ~gene, customdata = ~gene, source = "volcano_plot",
                 type = "scatter",
                 color = ~group_with_count,
                 colors = c("blue", "grey", "green", "red"),
                 mode = "markers",
                 marker = list(
                   opacity = 0.5,
                   line = list(
                     color = "black",
                     width = 1
                   )
                 )
    ) %>%
      layout(shapes = list(
        # Vertical line at foldchange
        list(
          type = 'line',
          x0 = foldchange,
          y0 = 0,
          x1 = foldchange,
          y1 = 1,
          yref = 'paper',
          line = list(color = "black", width = 2, dash = "dash")
        ),
        # Vertical line at -foldchange
        list(
          type = 'line',
          x0 = -foldchange,
          y0 = 0,
          x1 = -foldchange,
          y1 = 1,
          yref = 'paper',
          line = list(color = "black", width = 2, dash = "dash")
        ),
        # Horizontal line at -log10(slider_value)
        list(
          type = 'line',
          x0 = 0,
          x1 = 1,
          xref = 'paper',
          y0 = -log10(significance),
          y1 = -log10(significance),
          line = list(color = "black", width = 2, dash = "dash")
        )
      ),
      title = contrast,
      xaxis = list(title = "log2FC"),
      yaxis = list(title = paste0("-log10(", metric, ")"))
      )
  })
  
  observeEvent(event_data("plotly_click", source = "volcano_plot"), {
    click_data <- event_data("plotly_click", source = "volcano_plot")
    if (!is.null(click_data)) {
      gene_name <- click_data$customdata
      if (!is.null(gene_name)) {
        # Construct the URL for Gene Cards
        base_url <- "https://www.genecards.org/cgi-bin/carddisp.pl?gene="
        full_url <- paste0(base_url, gene_name)
        
        # Use JavaScript to open the URL in the user's browser
        shinyjs::runjs(sprintf('
                  var link = document.getElementById("gene_card_link");
                  link.href = "%s";
                  link.click();
                ', full_url))
      }
    }
  })
  
  observe({
    req(input$selectedGene) # Ensure a gene is selected
    metric <- input$metric
    
    # Access the current reactive data
    df <- volcano_data %>%
      filter(contrasts == input$contrast)
    
    df <- df[df$gene %in% input$selectedGene, ]
    
    list_of_traces <- lapply(1:nrow(df), function(i) {
      list(
        x = list(df$diff[i]),
        y = list(-log10(df[[input$metric]][i])),
        text = list(df$gene[i]),
        type = "scatter",
        mode = "markers",
        marker = list(
          size = 12,
          color = "yellow",
          opacity = 1,
          line = list(color = "black", width = 1)
        ),
        showlegend = FALSE,
        name = "highlight"
      )
    })
    
    # Delete the existing highlight trace
    plotlyProxy("volcano_plot", session) |>
      plotlyProxyInvoke("deleteTraces", list(4))
    
    # Add new traces for each highlighted gene
    for(trace in list_of_traces) {
      plotlyProxy("volcano_plot", session) |>
        plotlyProxyInvoke("addTraces", trace)
    }
  })
  
  ### Heatmap and boxplot
  ## Boxplot
  observe({
    updateSelectizeInput(session, "selectedGene_boxplot", choices = boxplot_data$gene, server = TRUE)
  })
  
  filtered_data <- reactive({
    req(input$selectedGene_boxplot)
    boxplot_data %>%
      filter(gene == input$selectedGene_boxplot)
  })
  
  deseq2_pvals_filtered <- reactive({
    req(input$selectedGene_boxplot)
    DESeq2_results_separated_yposition %>%
      filter(gene == input$selectedGene_boxplot)
  })
  
  output$geneBoxplot <- renderPlot({
    req(c(filtered_data(), deseq2_pvals_filtered(), input$selectedGene_boxplot))
    boxplot <- filtered_data()
    deseq2_pvals <- deseq2_pvals_filtered()
    selected_gene <- input$selectedGene_boxplot
    
    generate_boxplot(boxplot, selected_gene, deseq2_pvals)
  })
  
  output$open_gene_cards <- renderUI({
    shiny::a(
      h4(icon('fas fa-dna'),
         paste0("Gene card: ", input$selectedGene_boxplot),
         class = "btn btn-default action-button",
         style = "fontweight:600"),
      target = "_blank",
      href = paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=", input$selectedGene_boxplot)
    )
  })
  
  ## Heatmap
  # Update pathway choices based on search input
  observe({
    updateSelectizeInput(session, "selectedGenes_pathway", choices = boxplot_data$gene, server = TRUE)
  })
  
  pathways_with_genes <- reactive({
    req(input$selectedGenes_pathway)
    
    # Find pathways that include ALL the selected genes
    filtered_pathways <- all_pathways %>%
      filter(human_gene_symbol %in% input$selectedGenes_pathway) %>% 
      group_by(gs_name) %>%
      filter(n_distinct(human_gene_symbol) == length(input$selectedGenes_pathway)) %>%
      ungroup()
    
    return(filtered_pathways)
  })
  
  observe({
    if (length(input$selectedGenes_pathway) > 0) {
      updateSelectizeInput(session, "pathwayInput", choices = unique(pathways_with_genes()$gs_name), server = TRUE)
    } else {
      updateSelectizeInput(session, "pathwayInput", choices = unique(all_pathways$gs_name), server = TRUE)
    }
  })
  
  subset_genes <- reactive({
    selected_pathway_genes <- all_pathways %>%
      filter(gs_name == input$pathwayInput) %>%
      pull(gene_symbol) %>%
      unique()
    
    subset(hmap_data, rownames(hmap_data) %in% selected_pathway_genes)
  })
  
  observeEvent(input$show_heatmap, {
    subset_genes_matrix <- as.matrix(subset_genes())
    
    ht_group <- generate_heatmap(subset_genes_matrix)
    
    makeInteractiveComplexHeatmap(input, output, session, ht_group, "ht")
  })
}

shinyApp(ui = ui, server = server, options = list(launch.browser = TRUE))
