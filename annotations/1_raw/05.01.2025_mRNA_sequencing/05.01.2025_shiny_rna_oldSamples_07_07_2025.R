#packages needed: BiocManager
listOfPackages <- c("vissE","GSEABase","msigdb","statmod","openxlsx","ggrepel","preprocessCore","goat",
                    "shiny","readxl","ggplot2","dplyr","statmod","correlationAnalyzeR","msigdbr",
                    "dplyr","rstatix","ggpubr","tidyverse","ggsci","tibble","curl","reshape2",
                    "nlme","gridExtra","edgeR","sva","ComplexHeatmap","httr","igraph","GSVA",
                    "pheatmap","circlize","clusterProfiler","org.Mm.eg.db","org.Hs.eg.db",
                    "shinydashboard","pander","DESeq2","ReactomePA","DT","reactome.db","enrichplot","decoupleR") 
#check the newest versions for these packages

test_internet<-curl::has_internet()
if(!test_internet){
  Sys.setenv("HTTP_PROXY" = "10.1.200.1:8080")
  
  
  Sys.setenv("HTTPS_PROXY" = "10.1.200.1:8080")
}
for (i in listOfPackages){
  if(! i %in% installed.packages()){
    install.packages(i, dependencies = TRUE, quietly = TRUE)
  } 
}
for (i in listOfPackages){
  if(! i %in% installed.packages()){
    BiocManager::install(i, dependencies = TRUE, quietly = TRUE)
  }
}
for (i in listOfPackages){
  eval(parse(text=paste("try(library(",i,"),silent=TRUE)",sep="")))
}



########
ui<-function(request){
  navbarPage("RNA-Seq analysis",
             id = "tabs",
             tabPanel(
               "Get the data",
               tabsetPanel(type="tabs",id="get_the_data",
               tabPanel("Upload dataset",id="upload_dataset",
                   fixedRow(
                     column(3,
                            actionButton("Upload_data","Upload data")
                            ),
                     column(3,
                            fileInput('file1', 'Choose txt file',accept=c(".txt",".tabular"))
                     ),
                     column(3,
                            checkboxInput("file_nan","File created via Nans workflow",FALSE)%>%
                              tagList(
                                helpText(paste("If you generated the count table in Galaxy then click here, otherwise not."))  
                              )
                            ),
                     column(3,
                            textInput("NameFile1","Name of dataset","raw_dataset")
                     )
                   )
                 ),
               tabPanel("Choose dataset",id="choose_dataset",
                        tabsetPanel(type="tabs",id="choose_dataset_tabs",
                          tabPanel("Choose dataset",id="choose_data",
                        fixedRow(
                          column(3,
                                 actionButton("ActionButtonChangeRawData","Update raw dataset")
                          ),
                          column(3,
                                 uiOutput("DefineRawDataset")
                                 ),
                          column(3,
                                 selectInput("Species","Select the species",c("Human","Mouse"))
                          )
                        ),
                        fixedRow(
                          column(3,
                                 uiOutput("SelectedColumn")
                          ),
                          column(3,
                                 uiOutput("ColumnSelectorEnd")
                          ),
                          column(3,
                                 uiOutput("SelectedGene1")
                          ),
                          column(3,
                                 selectInput("gene_id_name","Type gene_id",c("ENSEMBL","ENTREZID","SYMBOL"),selected="ENSEMBL")
                          )
                        ),
                        fixedRow(
                          column(3,
                                 actionButton("ActionbuttomupdateTreat","Add metadata")%>%
                                   tagList(
                                     helpText(paste("Specify sample columns before adding metadata."))  
                                   )
                          ),
                          column(3,
                                 fileInput('file2', 'Choose metadata file',accept=c(".csv",".xlsx"))
                          )
                        ),
                        fixedRow(
                          column(3,
                                 uiOutput("ColumnTreatmentName")
                          ),
                          column(3,
                                 uiOutput("ColumnTreatment")
                          ),
                          column(3,
                                 uiOutput("ColumnBatch")
                          )
                        ),
                        fixedRow(
                          column(2,
                                 checkboxInput("manualltreat","Manually enter treatment",FALSE)
                          ),
                          column(2,
                                 checkboxInput("manuallbatch","Manually enter batch",FALSE)
                          )
                        ),
                        fixedRow(
                          conditionalPanel(condition="input.manualltreat==true",
                                           column(6,
                                                  textAreaInput("txtTreatment","Treatment names given as Trt1,Trt2,Trt3",value="",width='100%')
                                           )
                          ),
                          conditionalPanel(condition='input.manuallbatch==true',
                                             column(6,
                                                  textAreaInput("txtBatch","Batch names given as Trt1,Trt2,Trt1,Trt2","",width='100%')
                                             )
                            )
                          ),
                        fixedRow(
                          column(width=3,actionButton("actionButtom7","Show treatment tab")
                          ),
                          column(width=3,
                                 tableOutput("TreatmentTab")
                          )
                        )
                        ),
                        tabPanel("QC",
                                tabsetPanel(
                                  tabPanel("View dataset",
                                           fixedRow(
                                             column(12,
                                                      DT::dataTableOutput("ShowDataTrt")
                                                    )
                                             )
                                  ),
                                  tabPanel("Dimension reduction plot",
                                                    fixedRow(
                                                      column(width=3,
                                                             checkboxInput("add_lines_dimredraw","Draw lines between points",TRUE))
                                                    ),
                                                    fixedRow(
                                                      column(12,
                                                             plotOutput("FourthPlot")
                                                      )
                                                    )
                                           ),
                                  tabPanel("remove Columns",
                                           fixedRow(
                                            column(3,actionButton("actionButtomremovedata","Create new reduced dataset")
                                             ),
                                           column(3,
                                                  textInput("name_removed_sample","Name of reduced dataset","test")
                                                  ),
                                           column(3,
                                                  uiOutput("IDToChoose2")
                                           )
                                           ),
                                           fixedRow(
                                              column(12,
                                                     plotOutput("QCplotraw")
                                              )
                                            )
                                            
                                  )
                                )
                        )
                        
             )
               )
             )
             ),
             tabPanel(
               "Data check and batch correction",
               tabsetPanel(
                 tabPanel("Calculate Normalisation",
                          fixedRow(
                            column(2, actionButton("actionbuttomrunnormalisation","Run normalization")
                            ),
                            column(2,
                                   uiOutput("Selectrawdatanormalise")
                                   ),
                            column(3,
                                   uiOutput("name_dr_batch")
                            ),
                            column(2,
                                   selectInput("normmethod","Normalisation method",c("edgeR","DESeq2"))
                                   ),
                            column(2,
                                   conditionalPanel(condition = "input.normmethod=='edgeR' && input.BatchYesNo==true",
                                   selectInput("normMethodedgeR","Method for edge R batch adjustment",c("ComBat_seq","ComBat_ref"))
                                   )
                            )
                          ),
                          conditionalPanel(condition="input.normmethod=='edgeR'",
                                           fixedRow(
                                             column(3, 
                                                    selectInput("normMethod","normalisation method",choices = 
                                                                  c("TMM","TMMwsp","RLE","upperquartile","none"),selected="TMM")
                                             ),
                                             column(2, 
                                                    checkboxInput("filterbyExpr","filter genes by expression",TRUE)
                                             ),
                                             column(2, 
                                                    checkboxInput("estimateDisp","estimate dispersion",TRUE)
                                             )
                                           )
                          ),
                          fixedRow(
                            column(2,
                                   checkboxInput("BatchYesNo","Adjust for Batch effect",value=FALSE)
                            )
                            )
                 ),
                 tabPanel("Check normalisation",
                          tabsetPanel(
                            tabPanel("Choose result",
                          fixedRow(
                            column(3, 
                                   uiOutput("histnormdata")
                            )
                          ),
                          fixedRow(
                            column(12,
                                   DTOutput("data_table_dataset")
                            )
                          )),
                          tabPanel("plots",
                                   tabsetPanel(
                          tabPanel("Histogram of cpm",
                          fixedRow(
                            column(12,
                                   plotOutput("HistNorm")
                            )
                          )),
                          tabPanel("PCA plot",
                         fixedRow(
                           column(width=3,
                                  checkboxInput("add_lines_dimred","Draw lines between points",TRUE))
                         ),
                         fixedRow(
                           column(12,
                                  plotOutput("ThirdPlot")
                           )
                           )
                          ),
                         tabPanel("BCV Plot",
                         fixedRow(
                                    column(12,plotOutput("plotBCV")
                                           )
                         )
                          )
                                   )
                          ),
                          tabPanel("Download table",
                                   fixedRow(
                                     column(3,
                                            selectInput("tableshow","Choose table",c("normalized log cpm","normalized","raw"))
                                     ),
                                     column(4,
                                            checkboxInput("showGenelogcpm","Show table",value=TRUE)
                                     ),
                                     conditionalPanel(condition="input.tableshow=='normalized log cpm'",
                                                      column(2,
                                                             downloadButton("downloadDataButtom",label="Download")
                                                      )
                                     ),
                                     conditionalPanel(condition="input.tableshow=='normalized'",
                                                      column(2,
                                                             downloadButton("downloadDataButtom2",label="Download")
                                                      )
                                     ),
                                     conditionalPanel(condition="input.tableshow=='raw'",
                                                      column(2,
                                                             downloadButton("downloadDataButtom3",label="Download")
                                                      )
                                     )
                                   ),
                                   fixedRow(
                                     column(12,
                                            conditionalPanel(
                                              condition="input.showGenelogcpm==true",
                                              DT::dataTableOutput("text")))
                                   ),
                                   fixedRow(column(4,conditionalPanel(
                                     condition="input.downloadData==true",
                                     textInput("downloadTextName","Name of Download file"))),
                                     column(2,conditionalPanel(
                                       condition="input.downloadData==true",
                                       selectInput("typeDownloadData","Type of Download file",
                                                   "csv","csv")
                                     ))
                                   )
                          )
                 )
                 )
               )
             ),
             tabPanel(
               "DEG analysis",
               tabsetPanel(
                 tabPanel("Get DEG results",
                          tabsetPanel(
                 tabPanel("Calculate DEG results",
                          fixedPage(
                            conditionalPanel(
                              condition="input.exactorclassic=='classical'",
                              div(
                                h3("Specify a contrast, e.g. give group 'A' the value '-1' and group 'B' the value '1'. Then a
                        positive logFC indicates that the gene expression is higher in group 'B' and a neagtive log FC 
                        indicates the gene expression is higher in group 'A'."),
                                style = "color: blue;"
                              )
                            ),
                            conditionalPanel(
                              condition="input.exactorclassic=='exact'",
                              div(
                                h3("The reference group with the lower specified value in treatment assignment (in panel 'Get the data') will be the reference group, e.g. if you specified your treatments as '0' and '1' then '0' will become the reference group (or if you choose 'A' and 'B' then 'A' is the reference group)."),
                                style = "color: blue;"
                              )
                            ),
                            fixedRow(
                              column(3,actionButton("ActionButtomRunDEG","Run differential expression analysis")
                              ),
                              column(3,
                                     uiOutput("deg_datasetname")
                              ),
                              column(3,
                                     uiOutput("degdataname")
                              )
                            ),
                            fixedRow(
                              column(2,
                                     selectInput("exactorclassic","exact or classical test for DEG",c("exact","classical"),selected="classical")
                              ),
                              conditionalPanel(
                                condition="input.exactorclassic=='classical'",
                                column(4,
                                       textInput("txtContrast","Define the contrasts for statistical testing",width='100%')), 
                                column(4, 
                                       tableOutput("TobTagsContrast"))
                              )
                            )
                          )
                 ),
                 tabPanel("Upload DEG results",
                          fixedRow(
                            column(3,
                                   actionButton("Adddegobject","Add deg object")
                                   ),
                            column(3,
                                   textInput("NameDegAddObject","name to store results","uploaded_deg"))
                          ),
                          fixedRow(
                            column(3,
                                   fileInput('filedeg', 'Choose excel file',accept=c(".csv",".xlsx"))
                            ),
                            column(3,
                                   uiOutput("deg_data_var_gene")
                                   ),
                            column(3,
                                   uiOutput("deg_data_var_effect")
                            ),
                            column(3,
                                   uiOutput("deg_data_var_pvalue")
                            )
                          )
                 )
                          )
                 ),
                 tabPanel("Result",
                 tabsetPanel(
                   tabPanel("Choose DEG result",
                            fixedRow(
                              column(3,
                                     uiOutput("degdataname2")
                              )
                              ),
                            fixedRow(
                              column(12,
                                     DTOutput("data_table_deg")
                              )
                              )
                            ),
                 tabPanel("Result table",
                          fixedRow(
                            column(3,
                                   actionButton("SavefilteredObject","Save DEG object for OR analysis")
                            ),
                            column(3,
                                   uiOutput("namefilteredobject")
                            )
                          ),
                          fixedRow(
                            column(2,
                                   numericInput("log2valueTopTag","Filter value for |fold change|",value=1.5,0,10)
                            ),
                            column(2,
                                   selectInput("toptagporfdr","Choose fdr or pvalue as border",c("pvalue","FDR"),selected="FDR")
                            ),
                            column(2,
                                   numericInput("pvaluelogFC","(adjusted) p-value border DE",value=0.05,0,1)
                            ),
                            column(2,
                                   numericInput("TopTagN","Number of TopTags to Show",value=100000000,1,100000000)
                            ),
                            column(3,downloadButton("downloadTopTag",label="Download DEG table")
                            )
                          ),
                          fixedRow(column(12, 
                                          DT::dataTableOutput("topTagsDEG")))
                 ),
                 tabPanel("Figures",
                          tabsetPanel(
                            tabPanel("Heatmap",
                                     fixedRow(
                                       column(12,
                                              fixedRow(
                                                column(width=2,actionButton("actionButtom1","Create Heatmap plot")
                                                ),
                                                conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                                                 column(2,
                                                                        numericInput("heighth","height plot",500,100)
                                                                 ),
                                                                 column(2,
                                                                        numericInput("widthh","width plot",500,100)
                                                                 )
                                                ),
                                                column(2,
                                                       checkboxInput("manuallyheatmapplot","Manually create Heatmap")
                                                ),
                                                column(2,
                                                       checkboxInput("showplotsettingsheatmap","Show plot settings",FALSE))
                                              ),
                                              fixedRow(
                                                column(width=2,
                                                       actionButton("actionButtomsaveheatmap","Save Heatmap plot")
                                                ),
                                                column(4,
                                                       textInput("Heatmapplotsavename","name to save","heatmap",width='100%')
                                                )
                                              ),
                                              fixedRow(
                                                column(12,
                                                       conditionalPanel(
                                                         condition='input.manuallyheatmapplot==true',
                                                         uiOutput("ggplotcodeheatmap")
                                                       )
                                                )
                                              ),
                                              conditionalPanel(condition='input.showplotsettingsheatmap==true',
                                                               fixedRow(
                                                                 column(2,
                                                                        checkboxInput("chooseHeatman","Choose genes manual",value=FALSE)),
                                                                 column(2,
                                                                        conditionalPanel(
                                                                          condition="input.chooseHeatman==true",
                                                                          selectInput("typeHeatmap","Choose name type",c("SYMBOL","ENTREZID","ENSEMBL")))
                                                                 ),
                                                                 column(8,
                                                                        conditionalPanel(
                                                                          condition="input.chooseHeatman==true",
                                                                          textInput("txtHeatmap","Gene names for heatmap")
                                                                        )
                                                                 )
                                                               ),
                                                               fixedRow(
                                                                 column(2,
                                                                        checkboxInput("ShowAllGenesHeat","Show all degs",TRUE)
                                                                 ),
                                                                 conditionalPanel(condition='input.ShowAllGenesHeat==false',
                                                                                  column(2,
                                                                                         numericInput("TopTagNH","Number of degs to Show",value=100,1,100000000)
                                                                                  )
                                                                 )
                                                               ),
                                                               fixedRow(
                                                                 column(3,
                                                                        checkboxInput("name_rowsheatman","name genes",TRUE)
                                                                 ),
                                                                 column(3,
                                                                        checkboxInput("name_colsheatman","name samples",TRUE)
                                                                 ),
                                                                 column(3,
                                                                        checkboxInput("group_reordering","reorder groups",FALSE)
                                                                 ),
                                                                 conditionalPanel(condition='input.group_reordering==true',
                                                                                  column(3,
                                                                                         DTOutput("group_reordering_dat")
                                                                                  )
                                                                 )
                                                               )
                                              )
                                       )
                                     ),
                                     fixedRow(
                                       column(12,
                                              uiOutput("heatmap_pl")
                                       )
                                     )
                            ),
                            tabPanel("Volcano Plot",
                                     fixedRow(
                                       column(2,
                                              actionButton("actionButtom2","Create Volcano plot")
                                       ),
                                       conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                                        column(2,
                                                               numericInput("heightv","height plot",500,100)
                                                        ),
                                                        column(2,
                                                               numericInput("widthv","width plot",500,100)
                                                        )
                                       ),
                                       column(2,
                                              checkboxInput("manuallyvolcanoplot","Manually create Volcano")
                                       ),
                                       column(2,
                                              checkboxInput("showplotsettingsvolcano","Show plot settings",FALSE))
                                     ),
                                     fixedRow(
                                       column(width=2,
                                              actionButton("actionButtomsavevolcano","Save Heatmap plot")
                                       ),
                                       column(4,
                                              textInput("Volcanoplotsavename","name to save","volcano",width='100%')
                                       )
                                     ),
                                     conditionalPanel(
                                       condition="input.manuallyvolcanoplot==true",
                                       uiOutput("ggplotcodevolanco")
                                     ),
                                     conditionalPanel(condition='input.showplotsettingsvolcano==true',
                                                      fixedRow(
                                                        column(2,
                                                               checkboxInput("SelectXlimVolcano","Choose range x-axis",FALSE)
                                                        ),
                                                        conditionalPanel(
                                                          condition="input.SelectXlimVolcano==true",
                                                          column(2,
                                                                 numericInput("XminVolcano","min",0))
                                                        ),
                                                        conditionalPanel(
                                                          condition="input.SelectXlimVolcano==true",
                                                          column(2,
                                                                 numericInput("XmaxVolcano","max",4))
                                                        )
                                                      ),
                                                      fixedRow(
                                                        column(2,
                                                               checkboxInput("textlabelvolcano","Add text label",value=FALSE)
                                                        ),
                                                        column(2,
                                                               conditionalPanel(
                                                                 condition= "input.textlabelvolcano==true",
                                                                 checkboxInput("TopGenesOrLabel","Label genes by name (otherwise top genes)",F)
                                                               )
                                                        ),
                                                        column(2, conditionalPanel(
                                                          condition= "input.textlabelvolcano==true && input.TopGenesOrLabel==false",
                                                          numericInput("NumberTopGeneVolcano","Number of Genes to Label",20,0,NA)
                                                        )),
                                                        column(6, conditionalPanel(
                                                          condition= "input.textlabelvolcano==true && input.TopGenesOrLabel==true",
                                                          textInput("TextvolcanoLabel","Name of Genes to be labelled, Symbol name , seperated","",width="100%")
                                                        ))
                                                      )
                                     ),
                                     fixedRow(
                                       column(12,
                                              uiOutput("volcano_pl"))
                                     )
                            ),
                            tabPanel("Plots for individual genes",
                                     fixedRow(
                                       column(2,
                                              actionButton("update_barplots", "Create gene plots")
                                       ),
                                       column(2,
                                              numericInput("heightb","height plot",500,100)
                                       ),
                                       column(2,
                                              numericInput("widthb","width plot",500,100)
                                       ),
                                       column(2,
                                              checkboxInput("manuallybarplot","Manually create gene plot")
                                       ),
                                       column(2,
                                              checkboxInput("showplotsettingsbarplot","Show plot settings",FALSE))
                                     ),
                                     fixedRow(
                                       column(width=2,
                                              actionButton("actionButtomsavebarplot","Save Barplot")
                                       ),
                                       column(4,
                                              textInput("Barplotsavename","name to save","barplot",width='100%')
                                       )
                                     ),
                                     fixedRow(
                                       column(3,
                                              selectInput("txtBarplottype","Type of Gene name",c("SYMBOL","ENSEMBL","ENTREZID"))
                                       ),
                                       column(6,
                                              textInput("txtBarplot","Genes to use in Barplot",width='100%')
                                       )
                                     ),
                                     conditionalPanel(
                                       condition='input.manuallybarplot==true',
                                       uiOutput("ggplotcodebarplot")
                                     ),
                                     conditionalPanel(
                                       condition='input.showplotsettingsbarplot==true',
                                       fixedRow(
                                         column(3,
                                                selectInput("barplotmethod","How to plot data",c("barplot","boxplot","violinplot"),"barplot")
                                         ),
                                         column(2,
                                                checkboxInput("barplot_add_pvalue","add p-values",TRUE)
                                         )
                                       )
                                     ),
                                     fixedRow(
                                       uiOutput("BarplotOutput")
                                     )
                            ),
                            tabPanel("Quality checks",
                                     fixedRow(
                                       column(12,
                                              fixedRow(
                                                column(12, h3("QLDisp Plot"))),
                                              fixedRow(
                                                column(12,plotOutput("plotQLDisp"))))
                                     )
                            )
                          )
                 ),
                 tabPanel("Compare results",
                          fixedRow(
                            column(3,
                                   actionButton("actionbuttoncomparedeg","Compare Degs")
                            )
                          ),
                          fixedRow(
                            column(3,
                                   uiOutput("comparedeg1")
                            ),
                            column(3,
                                   uiOutput("columngenedeg1")
                            ),
                            column(3,
                                   uiOutput("columneffectdeg1")
                                   ),
                            column(3,
                                   uiOutput("columnsigncomparedeg1")
                                   )

                          ),
                          fixedRow(
                            column(3,
                                   uiOutput("comparedeg2")
                            ),
                            column(3,
                                   uiOutput("columngenedeg2")
                                   ),
                            column(3,
                                   uiOutput("columneffectdeg2")
                            ),
                            column(3,
                                   uiOutput("columnsigncomparedeg2")
                            )
                          ),
                          fixedRow(
                            column(3,
                                   numericInput("pvalthresholdcompare","pvalue threshold for significance",0.05,0,1)
                                   ),
                            column(3,
                                   numericInput("logFCthresholdcompare","FC threshold for significance",1.5,1,100000)
                                   )
                          ),
                          fixedRow(
                            column(6,
                            # Placeholder for scatterplot
                            uiOutput("deg_compare_plot")
                            ),
                          ),
                          fixedRow(
                            # Placeholder for barplots
                            uiOutput("deg_compare_barplots")
                          )
                 )
               )
             )
             )
             ),
             tabPanel("Over-representation analysis",
                                 tabsetPanel(
                        tabPanel("Calculate enriched pathways",
                                 fixedRow(
                                   column(3,
                                          actionButton("actionButtom3","Run Pathway Enrichment analysis...")),
                                   column(2,
                                          selectInput("EnrichmentMethod","Choose Enrichment Method",c("GO","kegg","wiki","reactome"))
                                   ),
                                   column(4,
                                          uiOutput("degresults")
                                   ),
                                   column(3,
                                          uiOutput("nameorresults")
                                   )
                                 )
                        ),
                          tabPanel("OR results",
                                   tabsetPanel(
                                     tabPanel("Choose result",
                                              column(6,
                                                     uiOutput("enrichedpathwayobj")
                                              ),
                                              column(9,
                                                     DTOutput("data_table")
                                                     )
                                     ),
                        tabPanel("Show enriched pathways",
                                 fixedRow(
                                   column(3,
                                          downloadButton("downloadDataenrichPath",label="Download Pathway Enrich Table")
                                   )
                                 ),
                                 fixedRow(
                                   column(12,
                                          DT::dataTableOutput("EnrichmentAnalysis")
                                   )
                                 )
                        ),
                        tabPanel("Plot results",
                                 tabsetPanel(
                                   tabPanel("Bubble Plot",
                                            fixedRow(
                                              column(2,
                                                     actionButton("actionButtom4","Create Bubble Plot")
                                              ),
                                              conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                                               column(2,
                                                                      numericInput("heightgob","height plot",500,100)
                                                               ),
                                                               column(2,
                                                                      numericInput("widthgob","width plot",1000,100)
                                                               )
                                              ),
                                              column(2,
                                                     checkboxInput("addbubbleplotgo","Manually create Bubbleplot")
                                              ),
                                              column(2,
                                                     checkboxInput("showplotsettingsbubbleplot","Show plot settings",FALSE)
                                              )
                                            ),
                                            fixedRow(
                                              column(width=2,
                                                     actionButton("actionButtomsavebubbleplot","Save Bubbleplot")
                                              ),
                                              column(4,
                                                     textInput("Bubbleplotsavename","name to save","bubbleplot_go",width='100%')
                                              )
                                            ),
                                            conditionalPanel(condition='input.addbubbleplotgo==true',
                                                             column(12,
                                                                    uiOutput("addbubbleplotgotext")
                                                             )
                                            ),
                                            conditionalPanel(condition = 'input.showplotsettingsbubbleplot==true',
                                                             fixedRow(
                                                               column(3,
                                                                      checkboxInput("nameDescrPathw","Choose specific pathways",value=FALSE)
                                                               ),
                                                               column(9,
                                                                      conditionalPanel(
                                                                        condition="input.nameDescrPathw==true",
                                                                        textInput("nameVecBubblePlot","Name of Pathway as given in description argument",value="",width='100%')
                                                                      )
                                                               )
                                                             ),
                                                             fixedRow(
                                                               column(3,
                                                                      checkboxInput("BubblePlotOnlyFirstN","Show only first n Pathways",value=TRUE)
                                                               ),
                                                               column(3,
                                                                      conditionalPanel(
                                                                        condition="input.BubblePlotOnlyFirstN==true",
                                                                        numericInput("nBubblePlot","Number of Pathways to show",value=10,1,100000)
                                                                      )
                                                               ),
                                                               column(3,
                                                                      selectInput("pvalorqvalBubblePlot","Show pvalue or qvalue",choices=c("pvalue","qvalue"),selected="qvalue")),
                                                               column(2,
                                                                      numericInput("pValLBubblePlot","Pvalue low",0,0,1)
                                                               ),
                                                               column(2,
                                                                      numericInput("pValHBubblePlot","Pvalue high",0.05,0,1)
                                                               )
                                                             ),
                                                             fixedRow(
                                                               column(2,
                                                                      numericInput("limitsLBubblePlot","Limits low",0)
                                                               ),
                                                               column(2,
                                                                      numericInput("limitsHBubblePlot","Limits high",20)
                                                               ),
                                                               column(2,
                                                                      numericInput("rangeLBubblePlot","Size low",4)
                                                               ),
                                                               column(2,
                                                                      numericInput("rangeHBubblePlot","Size high",10)
                                                               ),
                                                               column(2,
                                                                      numericInput("rangeLBubblePlotX","Range low X-axis",0,min=0)
                                                               ),
                                                               column(2,
                                                                      numericInput("rangeHBubblePlotX","Range high X-axis",100,max=100)
                                                               )
                                                             ),
                                                             fixedRow(
                                                               column(3,
                                                                      numericInput("SizeAxisText","Size axis text",16)
                                                               ),
                                                               column(3,
                                                                      numericInput("SizeAxisLabels","Size axis label",18)
                                                               ),
                                                               column(3,
                                                                      numericInput("SizeLegendText","Size legend text",14)
                                                               ),
                                                               column(3,
                                                                      numericInput("SizeLegendLabel","Size legend label",16))
                                                             )
                                            ),
                                            fixedRow(uiOutput("BubblePlot")
                                            )
                                   ),
                                   tabPanel("Plot gene expression",
                                            fixedRow(
                                              column(12,
                                                     fixedRow(
                                                       column(width=2,actionButton("actionButtomHeatmap2","Create Heatmap plot")
                                                       ),
                                                       conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                                                        column(2,
                                                                               numericInput("heighth2","height plot",500,100)
                                                                        ),
                                                                        column(2,
                                                                               numericInput("widthh2","width plot",500,100)
                                                                        )
                                                       ),
                                                       column(2,
                                                              checkboxInput("manuallyheatmapplot2","Manually create Heatmap")
                                                       ),
                                                       column(2,
                                                              checkboxInput("showplotsettingsheatmap2","Show plot settings",FALSE))
                                                     ),
                                                     fixedRow(
                                                       column(width=2,
                                                              actionButton("actionButtomsaveheatmap2","Save Heatmap plot")
                                                       ),
                                                       column(4,
                                                              textInput("Heatmapplotsavename2","name to save","heatmap",width='100%')
                                                       )
                                                     ),
                                                     fixedRow(
                                                       column(2,
                                                              selectInput("typeHeatmap2","Choose name type",c("SYMBOL","ENTREZID","ENSEMBL")))
                                                     ),
                                                     column(6,
                                                            textAreaInput("txtHeatmap2","Pathways to plot",rows=2,width='100%')
                                                     ),
                                                     column(3,
                                                            numericInput("numberheatmapsnextto","Number plots in row",2))
                                              ),
                                              fixedRow(
                                                column(12,
                                                       conditionalPanel(
                                                         condition='input.manuallyheatmapplot2==true',
                                                         uiOutput("ggplotcodeheatmap2")
                                                       )
                                                )
                                              ),
                                              conditionalPanel(condition='input.showplotsettingsheatmap2==true',
                                                               fixedRow(
                                                                 column(2,
                                                                        numericInput("HeatMapColRamp12","Minimum of Z-Score",value=-2)),
                                                                 column(2,
                                                                        numericInput("HeatMapColRamp22","Maximum of Z-Score",value=2)),
                                                                 column(2,
                                                                        numericInput("HeatMapColRamplo2","Number of Z-Score intervals",value=5)
                                                                 ),
                                                                 column(3,
                                                                        checkboxInput("group_reordering2","reorder groups",FALSE)
                                                                 ),
                                                                 conditionalPanel(condition='input.group_reordering2==true',
                                                                                  column(3,
                                                                                         DTOutput("group_reordering_dat2")
                                                                                  )
                                                                 )
                                                               )
                                              )
                                            )
                                            ,
                                            fixedRow(
                                              column(12,
                                                     uiOutput("heatmap_pl2")
                                              )
                                            )
                                   )
                                 )
                        )
                      )
                          )
                      )
             ),
             tabPanel("GSEA",
                      tabsetPanel(
             tabPanel(
               "GSEA analysis",
               tabsetPanel(
                           tabPanel("Run GSEA analysis",
               fixedRow(
                 column(3,
                        actionButton("actionButtom5","Run GSEA analysis")
                 ),
                 column(4,
                        uiOutput("gsea_degname")
                        ),
                 column(4,
                        uiOutput("namegsearesults"))
               ),
               fixedRow(
                 column(3,
                        selectInput("GSEADatabase","Choose GSEA Database",c("bader","msigdb","GO"))
                 ),
                 conditionalPanel(
                   condition="input.GSEADatabase=='msigdb'",
                   column(3,
                          selectInput("GSEADatabasemsigdb","Choose databases",c("Hallmark","Cytogenic bands","Perturbations",
                                                                                "Canonical pathways","BioCarta","KEGG","PID",
                                                                                "Reactome","miRNA targets","TF targets","Cancer gene neighborhoods",
                                                                                "Cancer modules","Oncogenic signatures",
                                                                                "Immunological signatures","Cell Type signatures"),multiple = TRUE,selected=c("Perturbations","Canonical pathways","BIOCARTA","PID"))
                   )
                 ),
                 column(3,
                        numericInput("minGSSize","mininal size of geneSet",10)
                 ),
                 column(3,
                        numericInput("maxGSSize","maximum size of geneSet",500)
                 )
                 )
               ),
               tabPanel("GSEA results",
                        tabsetPanel(
                          tabPanel("Choose gsea result",
                                   fixedRow(
                                   column(3,
                                   uiOutput("selectgsea")
                                   ),
                                   column(9,
                                          DTOutput("data_table_gsea")
                                   )
                                   )
                                   ),
                          tabPanel("Show GSEA results",
                                   fixedRow(
                          
                 column(2,
                        downloadButton("downloadDataenrichPathGSEA",label="Download GSEA analysis Table")
                 )
               ),
               fixedRow(
                 column(12,
                        DT::dataTableOutput("GSEA_analysis")
                 )
               )),
               tabPanel("Plot GSEA results",
                        tabsetPanel(
                          tabPanel("general setting",
               fixedRow(
                 column(3,
                        checkboxInput("nameDescrPathwGSEA","Choose specific pathways",value=FALSE)
                 ),
                 column(12,
                        conditionalPanel(
                          condition="input.nameDescrPathwGSEA==true",
                          textInput("nameVecBubblePlotGSEA","Name of Pathway as given in description argument",value="",width='100%')
                        )
                 )
                 
               )
               ),
               tabPanel("Bubble Plot",
               fixedRow(
                 column(12,
                        fixedRow(
                          column(2,
                                 actionButton("actionButtom6","Create Bubble Plot GSEA")
                          ),
                          conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                           column(2,
                                                  numericInput("heightgseab","height plot",600,100)
                                           ),
                                           column(2,
                                                  numericInput("widthgseab","width plot",1000,100)
                                           )
                          ),
                          column(2,
                                 checkboxInput("addbubbleplotgsea","manually code for bubble plot",FALSE)
                          ),
                          column(2,
                                 checkboxInput("showplotsettingsbubbleplotgsea","Show plot settings",FALSE)
                          )
                        ),
                        conditionalPanel(condition='input.addbubbleplotgsea==true',
                                         column(12,
                                                uiOutput("addbubbleplotgseatext")
                                         )
                        ),
                        fixedRow(
                          column(width=2,
                                 actionButton("actionButtomsavebubbleplotgsea","Save Bubbleplot")
                          ),
                          column(4,
                                 textInput("Bubbleplotgseasavename","name to save","bubbleplot_gsea",width='100%')
                          )
                        ),
                        conditionalPanel(condition='input.showplotsettingsbubbleplotgsea==true',
                                         fixedRow(
                                           column(3,
                                                  checkboxInput("BubblePlotOnlyFirstNGSEA","Show only first n Pathways",value=TRUE)
                                           ),
                                           column(3,
                                                  conditionalPanel(
                                                    condition="input.BubblePlotOnlyFirstNGSEA==true",
                                                    numericInput("nBubblePlotGSEA","Number of Pathways to show",value=10,1,100000)
                                                  )
                                           ),
                                           column(2,
                                                  selectInput("bbplotgseapvalorqval","Pvalue or qvalue for colour",c("pvalue","qvalue"),selected="qvalue")
                                           ),
                                           column(2,
                                                  numericInput("pValLBubblePlotGSEA","P/Qvalue low",0)
                                           ),
                                           column(2,
                                                  numericInput("pValHBubblePlotGSEA","P/Qvalue high",0.05)
                                           )
                                         ),
                                         fixedRow(
                                           column(2,
                                                  numericInput("limitsLBubblePlotGSEA","Limits low",0.8)
                                           ),
                                           column(2,
                                                  numericInput("limitsHBubblePlotGSEA","Limits high",6)
                                           ),
                                           column(2,
                                                  numericInput("rangeLBubblePlotGSEA","Size low",0.9)
                                           ),
                                           column(2,
                                                  numericInput("rangeHBubblePlotGSEA","Size high",10)
                                           )
                                           #,
                                           #column(2,
                                           #       numericInput("rangeLBubblePlotXGSEA","Range low X-axis",-1)
                                           #),
                                           #column(2,
                                           #       numericInput("rangeHBubblePlotXGSEA","Range high X-axis",1)
                                           #)
                                         ),
                                         fixedRow(
                                           column(3,
                                                  numericInput("SizeAxisTextGSEA","Size axis text",16)
                                           ),
                                           column(3,
                                                  numericInput("SizeAxisLabelsGSEA","Size axis label",18)
                                           ),
                                           column(3,
                                                  numericInput("SizeLegendTextGSEA","Size legend text",14)
                                           ),
                                           column(3,
                                                  numericInput("SizeLegendLabelGSEA","Size legend label",16))
                                         )
                        ),
                 )),
               fixedRow(
                 column(12,
                        uiOutput("BubblePlotGSEA")
                 )
               )
               ),
               tabPanel("Enrichment Map Plot",
               fixedRow(
                 conditionalPanel(
                   condition = "input.GSEADatabase!='GO1'",
                   id="test1",
                   fixedRow(
                     column(2,
                            actionButton("actionButtom31","Create Enrichment Map GSEA")
                     ),
                     conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                      column(2,
                                             numericInput("heightgseaenrich","height plot",600,100)
                                      ),
                                      column(2,
                                             numericInput("widthgseaenrich","width plot",1000,100)
                                      )
                     ),
                     column(2,
                            checkboxInput("addemapplotgsea","manually code for emap plot",FALSE)
                     ),
                     column(2,
                            checkboxInput("showplotsettingsemapplotgsea","Show plot settings",FALSE)
                     )
                   ),
                   conditionalPanel(condition='input.addemapplotgsea==true',
                                    column(12,
                                           uiOutput("addemapplotgseatext")
                                    )
                   ),
                   fixedRow(
                     column(width=2,
                            actionButton("actionButtomsaveemapplotgsea","Save emapplot")
                     ),
                     column(4,
                            textInput("emapplotgseasavename","name to save","emapplot_gsea",width='100%')
                     )
                   ),
                   fixedRow(
                     conditionalPanel(condition='input.showplotsettingsemapplotgsea==true',
                                      column(2,
                                             selectInput("coloremap","Pvalue or qvalue for colour",c("pvalue","qvalue"),selected="qvalue")
                                      ),
                                      column(2,
                                             numericInput("showcategoriesemap","Number of Categories",min=1,value=5)
                                      )
                     )
                   ),
                   fixedRow(
                     column(12,
                            uiOutput("GSEA_analysis_enrichmentmapplot")
                     )
                   )
                 )
                 )
               ),
                 tabPanel("Netmap Plot",
                   #fixedRow(
                   #  column(3,
                   #        checkboxInput("nameDescrPathwGSEA","Choose specific pathways",value=FALSE)
                   #),
                   #column(4,
                   #       conditionalPanel(
                   #         condition="input.nameDescrPathwGSEA==true",
                   #         textInput("nameVecBubblePlotGSEA","Name of Pathway as given in description argument",value="")
                   #       )
                   #)
               fixedRow(
                 conditionalPanel(
                   condition = "input.GSEADatabase!='GO1'",
                   fixedRow(
                     column(2,
                            actionButton("actionButtom32","Create Netmap GSEA")
                     ),
                     conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                      column(2,
                                             numericInput("heightgseanetmap","height plot",600,100)
                                      ),
                                      column(2,
                                             numericInput("widthgseanetmap","width plot",1000,100)
                                      )
                     ),
                     column(2,
                            checkboxInput("addnetmapplotgsea","manually code for netmap plot",FALSE)
                     ),
                     column(2,
                            checkboxInput("showplotsettingsnetmapplotgsea","Show plot settings",FALSE)
                     )
                   ),
                   conditionalPanel(condition='input.addnetmapplotgsea==true',
                                    column(12,
                                           uiOutput("addnetmapplotgseatext")
                                    )
                   ),
                   fixedRow(
                     column(width=2,
                            actionButton("actionButtomsavenetmapplotgsea","Save Netmapplot")
                     ),
                     column(4,
                            textInput("Netmapplotgseasavename","name to save","Netmapplot_gsea",width='100%')
                     )
                   ),
                   fixedRow(
                     conditionalPanel(condition='input.showplotsettingsnetmapplotgsea==true',
                                      column(3,
                                             checkboxInput("circularnetmap","Circular netmap plot",value=FALSE)
                                      ),
                                      column(2,
                                             numericInput("showcategoriesnetmap","Number of Categories",min=1,value=5)
                                      )
                     )
                   ),
                   fixedRow(
                     column(12,
                            uiOutput("GSEA_analysis_netmapplot")
                     )
                   )
                 )
                 )
               ),
                 tabPanel("Ridge Plot",
                   #fixedRow(
                   #  column(3,
                   #        checkboxInput("nameDescrPathwGSEA","Choose specific pathways",value=FALSE)
                   #),
                   #column(4,
                   #       conditionalPanel(
                   #         condition="input.nameDescrPathwGSEA==true",
                   #         textInput("nameVecBubblePlotGSEA","Name of Pathway as given in description argument",value="")
                   #       )
                   #)
               fixedRow(
                 conditionalPanel(
                   condition = "input.GSEADatabase!='GO1'",
                   fixedRow(
                     column(2,
                            actionButton("actionButtom34","Create Ridge GSEA")
                     ),
                     conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                      column(2,
                                             numericInput("heightgsearidge","height plot",600,100)
                                      ),
                                      column(2,
                                             numericInput("widthgsearidge","width plot",1000,100)
                                      )
                     ),
                     column(2,
                            checkboxInput("addridgeplotgsea","manually code for ridge plot",FALSE)
                     ),
                     column(2,
                            checkboxInput("showplotsettingsridgeplotgsea","Show plot settings",FALSE)
                     )
                   ),
                   conditionalPanel(condition='input.addridgeplotgsea==true',
                                    column(12,
                                           uiOutput("addridgeplotgseatext")
                                    )
                   ),
                   fixedRow(
                     column(width=2,
                            actionButton("actionButtomsaveridgeplotgsea","Save ridgeplot")
                     ),
                     column(4,
                            textInput("ridgeplotgseasavename","name to save","ridgeplot_gsea",width='100%')
                     )
                   ),
                   fixedRow(
                     conditionalPanel(condition='input.showplotsettingsridgeplotgsea==true',
                                      column(4,
                                             numericInput("showcategoriesridge","Number of Categories",min=1,value=5)
                                      )
                     )
                   ),
                   fixedRow(
                     column(12,
                            uiOutput("ridgeplotGSEA")
                     )
                   )
                 )
               )
               ),
               tabPanel("Running score Plot",
               fixedRow(
                 conditionalPanel(
                   condition = "input.GSEADatabase!='GO1'",
                   fixedRow(
                     column(2,
                            actionButton("actionButtomRunningScore","Create Running Score Plot")
                     ),
                     conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                      column(2,
                                             numericInput("heightgsearunningscore","height plot",600,100)
                                      ),
                                      column(2,
                                             numericInput("widthgsearunningscore","width plot",1000,100)
                                      )
                     ),
                     column(2,
                            checkboxInput("addrunningscoreplotgsea","manually code for runningscore plot",FALSE)
                     ),
                     column(2,
                            checkboxInput("showplotsettingsrunningscoreplotgsea","Show plot settings",FALSE)
                     )
                   ),
                   conditionalPanel(condition='input.addrunningscoreplotgsea==true',
                                    column(12,
                                           uiOutput("addrunningscoreplotgseatext")
                                    )
                   ),
                   fixedRow(
                     column(width=2,
                            actionButton("actionButtomsaverunningscoreplotgsea","Save runningscoreplot")
                     ),
                     column(4,
                            textInput("runningscoreplotgseasavename","name to save","runningscoreplot_gsea",width='100%')
                     )
                   ),
                   fixedRow(
                     column(8,
                            textAreaInput("NameRunningPlot","Name of pathways to plot",width='100%',rows=3)
                     )
                   ),
                   fixedRow(
                     column(12,
                            uiOutput("runningscoreplotGSEA")
                     )
                   )
                 )
                 )
               ),
                 tabPanel("Upsetplot",
                   #fixedRow(
                   #  column(3,
                   #        checkboxInput("nameDescrPathwGSEA","Choose specific pathways",value=FALSE)
                   #),
                   #column(4,
                   #       conditionalPanel(
                   #         condition="input.nameDescrPathwGSEA==true",
                   #         textInput("nameVecBubblePlotGSEA","Name of Pathway as given in description argument",value="")
                   #       )
                   #)
               fixedRow(
                 conditionalPanel(
                   condition = "input.GSEADatabase!='GO1'",
                   fixedRow(
                     column(2,
                            actionButton("actionButtom35","Create Upsetplot GSEA")
                     ),
                     conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                      column(2,
                                             numericInput("heightgseaupset","height plot",600,100)
                                      ),
                                      column(2,
                                             numericInput("widthgseaupset","width plot",1000,100)
                                      )
                     ),
                     column(2,
                            checkboxInput("addupsetplotgsea","manually code for upset plot",FALSE)
                     ),
                     column(2,
                            checkboxInput("showplotsettingsupsetplotgsea","Show plot settings",FALSE)
                     )
                   ),
                   conditionalPanel(condition='input.addupsetplotgsea==true',
                                    column(12,
                                           uiOutput("addupsetplotgseatext")
                                    )
                   ),
                   fixedRow(
                     column(width=2,
                            actionButton("actionButtomsaveupsetplotgsea","Save upsetplot")
                     ),
                     column(4,
                            textInput("upsetplotgseasavename","name to save","upsetplot_gsea",width='100%')
                     )
                   ),
                   fixedRow(
                     conditionalPanel(condition='input.showplotsettingsupsetplotgsea==true',
                                      column(4,
                                             numericInput("showcategoriesupset","Number of Categories",min=1,value=5)
                                      )
                     )
                   ),
                   fixedRow(
                     column(12,
                            uiOutput("upsetplotGSEA")
                     )
                   )
                 )
               )
               )
                 )
               )
             )
             )
             )
             ),
             tabPanel(
               "GOAT analysis",
               tabsetPanel(
                 tabPanel("calculate GOAT analysis",
                          fixedRow(
                            column(3,
                                   actionButton("actionButtomGOAT","Run GOAT analysis")
                            ),
                            column(4,
                                   uiOutput("GOAT_degname")
                            ),
                            column(4,
                                   uiOutput("nameGOATresults"))
                          ),
                          fixedRow(
                            column(3,
                                   selectInput("GOATDatabase","Choose GOAT Database",c("GO","Hallmark","Reactome","Wiki","bader"))
                            ),
                            conditionalPanel(
                              condition="input.GOATDatabase=='Msigdb'",
                              column(3,
                                     selectInput("GOATDatabasemsigdb","Choose databases",c("Hallmark","Cytogenic bands","Perturbations",
                                                                                           "Canonical pathways","BioCarta","KEGG","PID",
                                                                                           "Reactome","miRNA targets","TF targets","Cancer gene neighborhoods",
                                                                                           "Cancer modules","Oncogenic signatures",
                                                                                           "Immunological signatures","Cell Type signatures"),multiple = TRUE,selected=c("Perturbations","Canonical pathways","BIOCARTA","PID"))
                              )
                            ),
                            column(6,
                                   textInput("reloadpathgoat","path to gmt folder",getwd(),width='100%')
                                   )
                            ),
                          fixedRow(
                            column(3,
                                   numericInput("minGSSizeGOAT","mininal size of geneSet overlap",10)
                            ),
                            column(3,
                                   numericInput("maxGSSizeGOAT","maximum size of geneSet overlap",15000)
                            )
                          )
                 ),
               tabPanel("GOAT results",
                        tabsetPanel(
                          tabPanel("Choose GOAT result",
                                   column(3,
                                          uiOutput("selectgoat")
                                   ),
                                   column(9,
                                          DTOutput("data_table_goat")
                                   )
                                   ),
                          tabPanel("Show GOAT results",
                                   fixedRow(
                                     
                                     column(2,
                                            downloadButton("downloadDataenrichPathGOAT",label="Download GOAT analysis Table")
                                     )
                                   ),
                                   fixedRow(
                                     column(12,
                                            DT::dataTableOutput("GOAT_analysis")
                                     )
                                   )),
                          tabPanel("Plot GOAT results",
                                   tabsetPanel(
                                     tabPanel("Lolli/Barplot",
                                   fixedRow(
                                   column(3,
                                          actionButton("goat_actionbutton_plot","Create plot")
                                          )
                                   ),
                                   fixedRow(
                                      column(3,
                                             numericInput("goat_p_border","pvalue for pathway threshold",0.05,0,1)
                                      ),
                                   column(3,
                                    selectInput("goat_plot_type","plot type",c("lollipop","barplot"),"lollipop")
                                   ),
                                   column(3,
                                          numericInput("goat_topn","number of pathways to plot",10)
                                   ),
                                   column(3,
                                          checkboxInput("goat_show_pvalue","show p value",F)
                                   )
                                   ),
                                   fixedRow(
                                     column(12,
                                            uiOutput("goat_plot")
                                            )
                                   )
                                   ),
                                   tabPanel("Bubbleplot",
                                            tabPanel("Bubble Plot",
                                                     fixedRow(
                                                       column(2,
                                                              actionButton("actionButtonBubblePlotGOAT","Create Bubble Plot")
                                                       ),
                                                       conditionalPanel(condition="input.TypePlotSave!='pdf'",
                                                                        column(2,
                                                                               numericInput("heightgoatb","height plot",500,100)
                                                                        ),
                                                                        column(2,
                                                                               numericInput("widthgoatb","width plot",1000,100)
                                                                        )
                                                       ),
                                                       column(2,
                                                              checkboxInput("showplotsettingsbubbleplotgoat","Show plot settings",FALSE)
                                                       )
                                                     ),
                                                     conditionalPanel(condition = 'input.showplotsettingsbubbleplotgoat==true',
                                                                      fixedRow(
                                                                        column(3,
                                                                               checkboxInput("nameDescrPathwgoat","Choose specific pathways",value=FALSE)
                                                                        ),
                                                                        column(9,
                                                                               conditionalPanel(
                                                                                 condition="input.nameDescrPathwgoat==true",
                                                                                 textInput("nameVecBubblePlotgoat","Name of Pathway as given in id column",value="",width='100%')
                                                                               )
                                                                        )
                                                                      ),
                                                                      fixedRow(
                                                                        column(3,
                                                                          numericInput("goatbubble_pvalue","adjusted p-value border",0.05)
                                                                        ),
                                                                        column(3,
                                                                               numericInput("goatbubble_number","number of pathways to show",20)
                                                                               )
                                                                      )

                                                     ),
                                                     fixedRow(
                                                       column(12,
                                                              uiOutput("BubblePlotGOAT")
                                                       )
                                                     )
                                                     )
                        )
               )
               )
             )
             )
             )
             ),
             tabPanel("ssGSEA",
                      tabsetPanel(
                        tabPanel("Calculate ssGSEA",
                                 fixedRow(
                                   column(3,
                                          actionButton("actionButtonssgsea","Run ssGSEA analysis")
                                   ),
                                   column(3,
                                         uiOutput("ssgsea_name")
                                         ),
                                   column(3,
                                          selectInput("ssgsea_method","Method for sgsea",c("gsva","ssgsea"),"gsva")
                                   )
                                 ),
                                 fixedRow(
                                   column(3,
                                          uiOutput("ssgsea_database")
                                   ),
                                   column(3,
                                          selectInput("ssgseaDatabase","Choose pathway Database",c("GO","Kegg","Reactome","Wiki"))
                                   ),
                                   column(3,
                                          numericInput("minGSSizessgsea","mininal size of geneSet overlap",10)
                                   ),
                                   column(3,
                                          numericInput("maxGSSizessgsea","maximum size of geneSet overlap",15000)
                                   )
                                 )
                        ),
                        tabPanel("ssgsea results",
                                 tabsetPanel(
                                   tabPanel("Choose ssgsea result",
                                            uiOutput("selectssgsea")
                                            ),
                        tabPanel("Show ssgsea results",
                                 fixedRow(
                                   column(2,
                                          downloadButton("downloadDataenrichPathssgsea",label="Download ssgsea analysis Table")
                                   )
                                 ),
                                 fixedRow(
                                   column(12,
                                          DT::dataTableOutput("ssgsea_analysis")
                                   )
                                 )),
                        tabPanel("Plot ssgsea results",
                                 tabsetPanel(
                                   tabPanel("Heatmapl Plot",
                                            fixedRow(
                                              column(3,
                                                     actionButton("heatmapssgsea","create heatmap plot")
                                                     ),
                                              column(3,
                                                     checkboxInput("showPlotsettingsssgsea","Show plot settings",F)
                                                     )
                                              ),
                                              conditionalPanel(condition="input.showPlotsettingsssgsea==true",
                                                 fixedRow(
                                                column(3,
                                                       checkboxInput("ShowAllGenesHeatssgsea","Show all pathways",TRUE)
                                                ),
                                                conditionalPanel(condition='input.ShowAllGenesHeatssgsea==false',
                                                                 column(3,
                                                                        numericInput("TopTagNHssgsea","Number of degs to Show",value=100,1,100000000)
                                                                 )
                                                ),
                                                column(3,
                                                       checkboxInput("name_rowsheatmanssgsea","name samples",T)
                                                ),
                                                column(3,
                                                       checkboxInput("name_colsheatmanssgsea","name pathways",T)
                                                )
                                              ),
                                              fixedRow(
                                                column(3,
                                                        numericInput("p_value_ssgsea","Adj. pvalue border to show",0.05,min=0,max=1)
                                                       ),
                                                column(2,
                                                       numericInput("heighthssgsea","height plot",500,100)
                                                ),
                                                column(2,
                                                       numericInput("widthhssgsea","width plot",500,100)
                                                )
                                              )
                                            ),
                                            fixedRow(
                                              uiOutput("heatmapplssgsea")
                                            )
                                            ),
                                   tabPanel("Volcano Plot",
                                            fixedRow(
                                              column(3,
                                                     actionButton("ssgsea_volcano","Create volcano plot")
                                                     ),
                                              column(3,
                                                     checkboxInput("ssgsea_volcano_pl_settings","Show plot settings",F)
                                                     )
                                            ),
                                            conditionalPanel(condition="input.ssgsea_volcano_pl_settings==true",
                                              fixedRow(
                                                column(3,
                                                       numericInput("pvaluelogFCssgsea","pvalue border for significance",0.05,min=10^-10,max=1)
                                                       ),
                                                column(3,
                                                       numericInput("heightvssgsea","height plot",500,100)
                                                ),
                                                column(3,
                                                       numericInput("widthvssgsea","width plot",500,100)
                                                ),
                                                column(3,
                                                       checkboxInput("textlabelvolcanossgsea","label top pathways",F))
                                              )
                                            ),
                                            fixedRow(
                                              uiOutput("volcano_pl_ssgsea")
                                            )
                                   )
                                 )
                        )
                      )
                      )
                      )
             ),
             tabPanel("visse",
                      tabsetPanel(
                        tabPanel("Calculation",
                                 fixedRow(
                                   column(3,
                                          actionButton("runvissecomputeMsigOverlap","Run vissE analysis")
                                          ),
                                   column(3,
                                          uiOutput("namevisseoutput")
                                          )
                                 ),
                                 #fixedRow(
                                 #  column(3,
                                 #         actionButton("copyvisse","Copy results for visse cloud")
                                #          ),
                                #   column(3,
                                #          actionButton("openvissecloud","open visse cloud")
                                #          )
                                # ),
                                 fixedRow(
                                   column(3,
                                          uiOutput("vissechooseGSEA")
                                          ),
                                   column(3,
                                          checkboxInput("vissefilterresults","Filter results",value=T)
                                          ),
                                   conditionalPanel(
                                     condition="input.vissefilterresults==true",
                                     column(3,
                                            uiOutput("vissefiltercolumn")
                                            ),
                                     column(3,
                                            numericInput("vissefiltercutoff","Cut off for filtering",0.05))
                                   )
                                 ),
                                 fixedRow(
                                   column(3,
                                          selectInput("visse_measure","similarity measure",c("ari","jaccard","ovlapcoef"))
                                          ),
                                   column(3,
                                    numericInput("visse_thresh","specifying the threshold to discard pairs of gene sets",0.25,min=0,max=1)
                                   ),
                                   column(3,
                                          uiOutput("visseeffectsize")
                                          )
             )
             ),
             tabPanel("Choose result",
                      uiOutput("chooseVisseResult")
                      ),
             tabPanel("Plots",
                      uiOutput("plotContainer")
             ),
             tabPanel("cluster table",
                      DT::dataTableOutput("ShowVisseResultPathway")
             )
             )
             )
             )
             ),
             tabPanel("Transcription factor",
                      tabsetPanel(
                        tabPanel("Get TF results",
                      tabsetPanel(
                        tabPanel("Calculate TF",
                                 fixedRow(
                                   column(3,
                                          actionButton("runTF","Run Upstream regulator analysis")
                                          ),
                                   column(3,
                                          selectInput("TFmethod","method to use","collectri")
                                          ),
                                   column(3,
                                          uiOutput("degdataname3")
                                          ),
                                   column(3,
                                          uiOutput("TFresultname")
                                          )
                                 )
                        )
                      )
                      ),
                      tabPanel("Results",
                               tabsetPanel(
                                 tabPanel("Choose TF results",
                                          uiOutput("chooseTFResult")
                                 ),
                               tabPanel("Result table",
                                        fixedRow(
                                          column(3,
                                                        numericInput("TF_threshold_pval","p-value threshold",1,min=0.0000001,max=1)
                                                 ),
                                          column(3,
                                                 downloadButton("downloadTF",label="Download TF analysis Table")
                                                 )
                                          ),
                               fixedRow(column(12, 
                                               DT::dataTableOutput("TFresults"))
                                        )

                              ),
                      tabPanel("Figures",
                               tabsetPanel(
                                 tabPanel("Heatmap",
                                          fixedRow(
                                            column(3,
                                                   actionButton("ActionButtonHeatmapTF","Create Heatmap")
                                            ),
                                            column(3,
                                                   numericInput("widthhtf","Width of plot",800,min=300,max=10000)
                                                   ),
                                            column(3,
                                                   numericInput("heighthtf","Height of plot",800,min=300,max=10000)),
                                            column(3,
                                                   checkboxInput("ShowdetTF","Show detailed plot settings",F)
                                                   )
                                            ),
                                          conditionalPanel(condition="input.ShowdetTF==true",
                                          fixedRow(
                                            column(3,
                                                   checkboxInput("allTF","Plot all TF passing threshold",TRUE)
                                                   ),
                                            conditionalPanel(condition="input.allTF==false",
                                            column(3,
                                                   checkboxInput("TF_userspecify","User defined TF",T)
                                                   ),
                                            conditionalPanel(condition="input.TF_userspecify==false",
                                                             column(3,
                                                                    numericInput("TF_number_heatmap","Number of TF to plot",20,min=1,max=10000)
                                                             )
                                            ),
                                            conditionalPanel(condition="input.TF_userspecify==true",
                                                             column(3,
                                                                    textAreaInput("TF_userspecified","Number of TF to plot","",width='100%')
                                                             )
                                            )
                                            )
                                          ),
                                          fixedRow(
                                            column(3,
                                                   checkboxInput("name_rowsheatmantf","show TF names",T)
                                            ),
                                            column(3,
                                                   checkboxInput("name_colsheatmantf","show sample names",T)
                                                   )
                                          )
                                          ),
                                          fixedRow(
                                            uiOutput("plotheatmaptf")
                                          )
                                          ),
                                 tabPanel("Barplot",
                                          fixedRow(
                                            column(3,
                                                   actionButton("ActionButtonBarplotTF","Create Barplot")
                                            ),
                                            column(3,
                                                   numericInput("widthbarplottf","Width of plot",800,min=300,max=10000)
                                            ),
                                            column(3,
                                                   numericInput("heightbarplottf","Height of plot",800,min=300,max=10000))
                                          ),
                                          fixedRow(
                                            column(3,
                                                   checkboxInput("TF_userspecifiedBarplot","choose the TF",F)
                                                   ),
                                            conditionalPanel(condition='input.TF_userspecifiedBarplot==false',
                                                             column(3,
                                                                    numericInput("numbertfBarplot","number of TF to plot",10)
                                                             )
                                            ),
                                            conditionalPanel(condition='input.TF_userspecifiedBarplot==true',
                                                             column(3,
                                                                    textAreaInput("tfbarplot","Name of the TF")%>%tagList(helpText("should be comma seperated without empty space"))
                                                             )
                                            )
                                            
                                          ),
                                          fixedRow(
                                            uiOutput("plotbarplottf")
                                          )
                                          )
                               )
                               )
                               )
                      )
             )
             ),
             tabPanel(
               "Other",
               tabsetPanel(
                 tabPanel("Report generation",
               fixedRow(
                 column(3,
                        actionButton("generate_report","generate report")
                        ),
                 column(3,
                        checkboxInput("savefilereport","save the files used to generate report",F)
                 ),
                 column(3,
                        checkboxInput("savesession","save the session before creating the report.",T)
                        )
               ),
               fixedRow(
                 column(6,
                        textAreaInput("reloadpath","Path to project folder",getwd(),width='100%')
                 ),
                 column(3,
                        actionButton("update_btn", "Check path")
                 )
               )
               ),
               tabPanel("Download",
               fixedRow(
                 column(6,downloadButton("report_button", "Generate report")
                 )
               )
               ),
               tabPanel("save session",
               fixedRow(
                 column(3,
                        actionButton("ActionButtonSave","save shiny session")
                 ),
                 column(6,
                        textInput("bookmarksavepath","Path to save Bookmark data",value=getwd(),width='100%')
                 )
               )
               ),
               tabPanel("load session",
                        fixedRow(
                          column(3,
                                 actionButton("update_btn2","Load old session")
                          ),
                          column(3,
                                 fileInput('file2', 'Choose old session',accept=c(".rds"))
                          )
                        )
               ),
               tabPanel("Debug mode",
               fixedRow(
                 column(3,
                        actionButton("changedebugmode", "change to debug mode")
                 ),
                 column(3,
                        actionButton("getTimeButton", "Get Current Time")
                 ),
                 column(6,
                        textOutput("currentTime")
                 ),
                 column(3,
                        checkboxInput("autosave","save automatic",F)
                 )
                )
               ),
               tabPanel("Check Internet",
                        column(3,
                               selectInput("private_computer","private or UKD computer",c("private","UKD"),selected="UKD")
                               ),
                        column(3,
                               actionButton("testInternet","Test internet connection.")
                               )
                        )
               )
               
             
  )
  )
}
server = function(input, output,session){
  options(shiny.maxRequestSize=1000*1024^2)
  https<-reactiveVal(list())
  names_running_score<-reactiveVal(NULL)
  BubblePlotGSEA_r<- reactiveVal(NULL)
  TF_results<-reactiveVal(list())
  TF_statistic_results<-reactiveVal(list())
  TF_database<-reactiveVal(list())
  netmapGSEA_r<- reactiveVal(NULL)
  actual_data_set<-reactiveVal(NULL)
  actual_data_set_name<-reactiveVal(NULL)
  batch_adj_data<-reactiveVal(list())
  ridgeplotGSEA_r<- reactiveVal(NULL)
  upsetplotGSEA_r<- reactiveVal(NULL)
  gsea_plot_r<- reactiveVal(NULL)
  enrichmentmapGSEA_r<- reactiveVal(NULL)
  gsea_results<-reactiveVal(list())
  plotdata<-reactiveVal(list())
  visse_results<-reactiveVal(list())
  goat_results<-reactiveVal(list())
  ssgsea<-reactiveVal(list())
  ssgsea_results<-reactiveVal(list())
  genelist_results<-reactiveVal(list())
  deg_results<-reactiveVal(list())
  deg_results_filtered<-reactiveVal(list())
  or_results<-reactiveVal(list())
  data_results<-reactiveVal(list())
  raw_data<-reactiveVal(list())
  batch_adjusted_data<-reactiveVal(list())
  design_results<-reactiveVal(list())
  metadata <- reactiveVal(list())
  degdata <- reactiveVal(list())
  BubblePlot_r<- reactiveVal(NULL)
  volcano_pl_r<- reactiveVal(NULL)
  heatmap_pl_r<-reactiveVal(NULL)
  heatmap_pl_r2<-reactiveVal(NULL)
  volcano_nr<-reactiveVal(0)
  heatmap_nr<-reactiveVal(0)
  bubbleplot_nr<-reactiveVal(0)
  bubbleplotgsea_nr<-reactiveVal(0)
  barplot_gene_names<-reactiveVal(NULL)
  name_heatmap_2<-reactiveVal(NULL)
  GSEA_analysis_r<-reactiveVal(NULL)
  GOAT_analysis_r<-reactiveVal(NULL)
  GSEA_analysis_r2<-reactiveVal(NULL)
  GOAT_analysis_r2<-reactiveVal(NULL)
  actual_group_ordering<-reactiveVal(NULL)
  actual_group_ordering2<-reactiveVal(NULL)
  runningscore_plot_gsea_r<-reactiveVal(NULL)
  EnrichmentAnalysis_r<-reactiveVal(NULL)
  first_calc<-reactiveVal(NULL)
  first_calc_raw<-reactiveVal(NULL)
  data_set_loaded<-reactiveVal(NULL)
  Design_r<-reactiveVal(NULL)
  gene_list<-reactiveVal(NULL)
  term_2_gene<-reactiveVal(NULL)
  barplot_genes<-reactiveVal(NULL)
  tTag_new<-reactiveVal(NULL)
  tTag_all<-reactiveVal(NULL)
  glmQLFTestfit_l<-reactiveVal(list())
  observeEvent(input$ActionButtonSave,{
    L<-list("ssgsea"=ssgsea(),"ssgsea_results=ssgsea_results()",
         "names_running_score"=names_running_score(),
         "BubblePlotGSEA_r"= BubblePlotGSEA_r(),
         "netmapGSEA_r"= netmapGSEA_r(),
         "actual_data_set"=actual_data_set(),
         "actual_data_set_name"=actual_data_set_name(),
         "batch_adj_data"=batch_adj_data(),
         "ridgeplotGSEA_r"= ridgeplotGSEA_r(),
         "upsetplotGSEA_r"= upsetplotGSEA_r(),
         "gsea_plot_r"= gsea_plot_r(),
         "enrichmentmapGSEA_r"= enrichmentmapGSEA_r(),
         "gsea_results"=gsea_results(),
         "plotdata"=plotdata(),
         "visse_results"=visse_results(),
         "goat_results"=goat_results(),
         "genelist_results"=genelist_results(),
         "deg_results"=deg_results(),
         "deg_results_filtered"=deg_results_filtered(),
         "or_results"=or_results(),
         "data_results"=data_results(),
         "raw_data"=raw_data(),
         "batch_adjusted_data"=batch_adjusted_data(),
         "design_results"=design_results(),
         "metadata "= metadata(),
         "degdata "= degdata(),
         "BubblePlot_r"= BubblePlot_r(),
         "volcano_pl_r"= volcano_pl_r(),
         "heatmap_pl_r"=heatmap_pl_r(),
         "heatmap_pl_r2"=heatmap_pl_r2(),
         "volcano_nr"=volcano_nr(),
         "heatmap_nr"=heatmap_nr(),
         "bubbleplotgsea_nr"=bubbleplotgsea_nr(),
         "barplot_gene_names"=barplot_gene_names(),
         "name_heatmap_2"=name_heatmap_2(),
         "actual_group_ordering"=actual_group_ordering(),
         "actual_group_ordering2"=actual_group_ordering2(),
         "runningscore_plot_gsea_r"=runningscore_plot_gsea_r(),
         "EnrichmentAnalysis_r"=EnrichmentAnalysis_r(),
         "first_calc"=first_calc(),
         "first_calc_raw"=first_calc_raw(),
         "data_set_loaded"=data_set_loaded(),
         "Design_r"=Design_r(),
         "gene_list"=gene_list(),
         "term_2_gene"=term_2_gene(),
         "barplot_genes"=barplot_genes(),
         "tTag_new"=tTag_new(),
         "tTag_all"=tTag_all(),
         "TF_results"=TF_results(),
         "glmQLFTestfit_l"=glmQLFTestfit_l())
    erg<-try(base::saveRDS(L,file="saved_file.rds"),silent=T)
    if(any(class(erg)=="try-error")){
      showModal(modalDialog(
        title = "Failed to save data.",
        paste("Failed with error:",erg[1]),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
    }
    else{
      showModal(modalDialog(
        title = "Successfully saved data.",
        paste("Saved data to", getwd()),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
    }
  })
  observeEvent(input$runTF,{
    metadata<-metadata()
    name<-metadata$deg[[input$degdataname3]]$normalized.dataset
    counts<-data_results()[[name]]
    # Filter top TFs in both signs
    f_contrast_acts <- degdata()[[input$degdataname3]] %>%
      dplyr::mutate(rnk = NA)
    
    msk <- f_contrast_acts$logFC > 0
    f_contrast_acts[msk, 'rnk'] <- rank(-f_contrast_acts[msk, 'F'])
    f_contrast_acts[!msk, 'rnk'] <- rank(-abs(f_contrast_acts[!msk, 'F']))
    
    if(is.null(TF_database()[[input$TFmethod]])){
    net <- decoupleR::get_collectri(organism=ifelse(metadata$raw_data[[metadata$datasets[[name]]$parameter$original.dataset]]$upload$species=="Human"
                                                    ,"human","mouse"), split_complexes=FALSE)
    }
    else{
      net<-TF_database()[[input$TFmethod]]
    }
    if(class(counts)!="DGEList" & metadata$datasets[[name]]$parameter$batch.adjusted){
      erg<-try(counts<-as.data.frame(cbind(rownames(data_results()[[input$degdataname3]]),edgeR:::cpm(batch_adj_data()[[input$degdataname3]], log = T))))
      if(any(class(erg)=="try-error")){
      showModal(modalDialog(
        title = "Problem in data generation.",
        paste("TF is not implemented for DESeq2 and batch adjustment. Please use edgeR for this task."),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
      }
    }
    else if(class(counts)!="DGEList" & !metadata$datasets[[name]]$parameter$batch.adjusted){
      as.data.frame(cbind(rownames(assays(data_results()[[input$histnormdata]])[[1]]),edgeR:::cpm(assays(data_results()[[input$histnormdata]])[[1]])))
    }
    else if(class(counts)=="DGEList"){
      counts<-edgeR:::cpm(data_results()[[name]], log = T)
      rownames(counts)<-data_results()[[name]]$genes[,1]
    }
    genetype<-metadata$raw_data[[metadata$datasets[[name]]$parameter$original.dataset]]$upload$gene_type
    if(genetype!="SYMBOL"){
      if(metadata$raw_data[[metadata$datasets[[name]]$parameter$original.dataset]]$upload$species=="Human"){
        d <- rownames(counts) %>%
          bitr(.,fromType = genetype, toType = c("SYMBOL"),
               OrgDb = org.Hs.eg.db)
        m_id <- match(d[[genetype]], rownames(counts))  # Match based on original gene type
        
        # Subset counts and update row names
        counts_filtered <- counts[na.omit(m_id), , drop = FALSE]  
        rownames(counts_filtered) <- d$SYMBOL[!is.na(m_id)]
        counts<-counts_filtered
        }
      if(metadata$raw_data[[metadata$datasets[[name]]$parameter$original.dataset]]$upload$species=="Mouse"){
          d <- rownames(counts) %>%
            bitr(.,fromType = genetype, toType = c("SYMBOL"),
                 OrgDb = org.Mm.eg.db)
          m_id <- match(d[[genetype]], rownames(counts))  # Match based on original gene type
          
          # Subset counts and update row names
          counts_filtered <- counts[na.omit(m_id), , drop = FALSE]  
          rownames(counts_filtered) <- d$SYMBOL[!is.na(m_id)]
          counts<-counts_filtered
      }
    }
    if(nrow(counts)==0){
      showModal(modalDialog(
        title = "No valid matrix found.",
        paste("The input for tf analysis was found to wrong. The type of input was:", class(counts),sep=""),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    sample_acts <- run_ulm(mat=counts, net=net, .source='source', .target='target',
                           .mor='mor', minsize = 5)
    treat<-metadata$datasets[[name]]$treatment_definition
    names(treat)<-unique(sample_acts$condition)
    sample_acts2<-sample_acts
    sample_acts2$treat<-factor(treat[sample_acts2$condition])
    if(length(levels(sample_acts2$treat))!=2){
      sample_acts2$diff_cond_score<-NA
      Dat_out<-NULL
      for(i in unique(sample_acts2$source)){
        sample_acts2$diff_cond_score[which(sample_acts2$source==i)]<-kruskal.test(sample_acts2$score[which(sample_acts2$source==i)]~sample_acts2$treat[which(sample_acts2$source==i)])$p.value
        Dun_res <- dunn_test(data = sample_acts2[which(sample_acts2$source==i),], formula = as.formula("score ~ treat"), p.adjust.method = "holm")  # Adjust formula
        Dat<-cbind(i,Dun_res)
        colnames(Dat)[1]<-c("TF")
        Dat_out<-rbind(Dat_out,Dat)
      }
      final_df <- sample_acts2 %>%
        group_by(source, treat) %>%
        summarise(
          avg_score = mean(score, na.rm = TRUE),
          p_value = dplyr::first(diff_cond_score)) %>%
        pivot_wider(names_from = treat, values_from = avg_score, names_prefix = "mean_") %>%
        ungroup()
      final_df$p_adjust<-p.adjust(final_df$p_value,method="BH")
      tf_stat<-TF_results()
      tf_stat[[input$TFresultname]]<-final_df
      tf_stat[[paste0(input$TFresultname,"_posthoc")]]<-Dat_out
      TF_results(tf_stat)
    }
    else{
      sample_acts2$diff_cond_score<-NA
      for(i in unique(sample_acts2$source)){
        sample_acts2$diff_cond_score[which(sample_acts2$source==i)]<-wilcox.test(sample_acts2$score[which(sample_acts2$source==i)]~sample_acts2$treat[which(sample_acts2$source==i)])$p.value
      }
      final_df <- sample_acts2 %>%
        group_by(source, treat) %>%
        summarise(
          avg_score = mean(score, na.rm = TRUE),
          p_value = dplyr::first(diff_cond_score)) %>%
        pivot_wider(names_from = treat, values_from = avg_score, names_prefix = "mean_") %>%
        ungroup()
      final_df$p_adjust<-p.adjust(final_df$p_value,method="BH")
      tf_stat<-TF_results()
      tf_stat[[input$TFresultname]]<-final_df
      TF_results(tf_stat)
    }
    
    ###
    #run TF with F-score of TF
    
    deg<-degdata()[[input$degdataname3]]
    deg<-deg[which(!is.na(deg$gene_symbol)&!duplicated(deg$gene_symbol)),]
    rownames(deg)<-deg$gene_symbol
    deg[,'F']<-ifelse(deg[,'logFC']<0,-deg[,'F'],deg[,'F'])
    contrast_acts <- decoupleR::run_ulm(mat = deg[, 'F', drop = FALSE], 
                                        net = net, 
                                        .source = 'source', 
                                        .target = 'target',
                                        .mor='mor', 
                                        minsize = 5)
    contrast_acts$p_adjust<-p.adjust(contrast_acts$p_value,method="BH")
    
    contrast_acts_FC <- decoupleR::run_ulm(mat = deg[, 'logFC', drop = FALSE], 
                                        net = net, 
                                        .source = 'source', 
                                        .target = 'target',
                                        .mor='mor', 
                                        minsize = 5)
    contrast_acts_FC$p_adjust<-p.adjust(contrast_acts_FC$p_value,method="BH")
    
    tf_result<-TF_results()
    tf_result[[paste0(input$TFresultname,"_sample_tab")]]<-sample_acts
    tf_result[[paste0(input$TFresultname,"_contrast_act_FC")]]<-contrast_acts_FC
    tf_result[[paste0(input$TFresultname,"_contrast_act_F")]]<-contrast_acts
    TF_results(tf_result)
    TF_data<-TF_database()
    TF_data[[input$TFmethod]]<-net
    TF_database(TF_data)
    metadata$tf[[input$TFresultname]]<-data.frame("name"=input$TFresultname,"method"=input$TFmethod,"deg_object"=input$degdataname3,"normalized_object"=name)
    if(is.null(metadata[["TF"]][["complete"]])){
      metadata[["TF"]][["complete"]]<-data.frame("name"=input$TFresultname,"method"=input$TFmethod,"deg_object"=input$degdataname3,"normalized_object"=name)
    }
    else{
      if(length(w<-which(metadata[["TF"]][["complete"]]$name==input$TFresultname))>0){
        metadata[["TF"]][["complete"]][w,]<-c("name"=input$TFresultname,"method"=input$TFmethod,"deg_object"=input$degdataname3,"normalized_object"=name)
      }
      else{
        metadata[["TF"]][["complete"]]<-rbind(metadata[["TF"]][["complete"]],data.frame("name"=input$TFresultname,"method"=input$TFmethod,"deg_object"=input$degdataname3,"normalized_object"=name))
      }
    }
    raw_dataset<-metadata$datasets[[name]]$parameter[["original.dataset"]]
    if(!is.null(raw_dataset)){
      if(is.null(metadata[["raw_data"]][[raw_dataset]][["TF"]])){
        metadata[["raw_data"]][[raw_dataset]][["TF"]]<-data.frame("TF"=input$TFresultname)
      }
      else{
        metadata[["raw_data"]][[raw_dataset]][["TF"]]<-rbind(metadata[["raw_data"]][[raw_dataset]][["TF"]],
                                                             data.frame("TF"=input$TFresultname))
        
      }
    }
    metadata(metadata)
    showModal(modalDialog(
      title = "TF analysis done.",
      paste("The result is saved as:",input$TFresultname),
      easyClose = TRUE,
      footer = modalButton("Close")
    ))
  })
  #xxx 
  #Make option to show heatmap and barplot for each tf- let user choose
  #Also heatmap with detf
  observeEvent(input$ActionbuttomupdateTreat,{
    metadata<-meta_data()
      dat_set_old<-raw_data()[[actual_data_set_name()]]
      dat_set<-raw_data()[[actual_data_set_name()]]
      zaehler<-0
      w1<-which(colnames(dat_set)==input$SelectedColumn)
      while(length(w1)==0){
        w_old<-which(colnames(dat_set_old)==input$SelectedColumn)+zaehler
        w1<-which(colnames(dat_set)==colnames(dat_set_old)[w_old])
        zaehler<-zaehler+1
      }
      zaehler<-0
      w2<-which(colnames(dat_set)==input$SelectedColumnLast)
      while(length(w2)==0){
        w_old<-which(colnames(dat_set_old)==input$SelectedColumnLast)-zaehler
        w2<-which(colnames(dat_set)==colnames(dat_set_old)[w_old])
        zaehler<-zaehler+1
      }
      w1_old<-which(colnames(dat_set_old)==input$SelectedColumn)
      w2_old<-which(colnames(dat_set_old)==input$SelectedColumnLast)
      Samples<-colnames(dat_set)[w1:w2]
      Samples_old<-colnames(dat_set_old)[w1_old:w2_old]
      w<-which(!Samples_old %in%
                 metadata[,input$ColumnTreatmentName])
      if(!all(Samples_old %in%metadata[,input$ColumnTreatmentName])){
        showModal(modalDialog(
          title = "Not all sample names found.",
          paste("The following patients name are missing:",paste(Samples_old[w],collapse=","),collapse=""),
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        return(NULL)
      }
      else{
        w_ind<-sapply(Samples_old,function(z){
          which(metadata[,input$ColumnTreatmentName]==z)
        })
        updateTextAreaInput(session,
                            "txtTreatment", value = paste(metadata[w_ind,input$ColumnTreatment],collapse=","))
        metadata[["raw_data"]][[actual_data_set_name()]]$upload$treatment<-paste(metadata[w_ind,input$ColumnTreatment],collapse=",")
        
        updateTextAreaInput(session,
                            "txtBatch", value = paste(metadata[w_ind,input$ColumnBatch],collapse=","))
        metadata[["raw_data"]][[actual_data_set_name()]]$upload$batch<-paste(metadata[w_ind,input$ColumnBatch],collapse=",")
      }
  })
  deg_data_upload<-reactive({
    inFile <- input$filedeg$datapath
    if(grepl(".csv",inFile)){
      deg_data<-read.csv2(inFile,sep="\t",header=TRUE)
    }
    if(grepl(".xlsx",inFile)){
      deg_data<-read.xlsx(inFile,sep="\t",colNames=TRUE)
    }
    deg_data
  })
  meta_data<-reactive({
    inFile <- input$file2$datapath
    if(grepl(".csv",inFile)){
      metadata<-read.csv2(inFile,sep="\t",header=TRUE)
    }
    if(grepl(".xlsx",inFile)){
      metadata<-read.xlsx(inFile,sep="\t",colNames=TRUE)
    }
    metadata
  })
  observeEvent(input$Upload_data,{
    https<-https()
    https[["https_proxy"]]<-Sys.getenv("HTTPS_PROXY")
    https[["http_proxy"]]<-Sys.getenv("HTTP_PROXY")
    https(https)
    inFile <- input$file1
      if(is.null(inFile)) return(NULL)
      if(input$file_nan){
        datset_name<-as.data.frame(read.table(inFile$datapath, 
                                              sep = "\t", header=FALSE,nrows=1))
        datset<-as.data.frame(read.table(inFile$datapath, 
                                         sep = "\t", header=FALSE,skip=1))
        if(length(datset_name)!=ncol(datset)){
          colnames(datset)<-c("gene_id",datset_name)
        }
        else{
          colnames(datset)<-c(datset_name)
        }
        if(length(str_split_i(datset$gene_id, "\\.", 1))==0){
          showModal(modalDialog(
            title = "Not Nans workflow",
            "The gene names do not match the expected outcome of Nans workflow",
            easyClose = TRUE,
            footer = modalButton("Close")
          ))
          return(NULL)
        }
        datset$gene_id<-str_split_i(datset$gene_id, "\\.", 1)
      }
      else{
        datset<-as.data.frame(read.table(inFile$datapath, 
                                         sep = "\t", header=TRUE))
      }
      rdata<-raw_data()
      rdata[[input$NameFile1]]<-datset
      raw_data(rdata)
      metadata<-metadata()
      metadata[["raw_data"]][[input$NameFile1]][["upload"]]<-data.frame("time"=Sys.time(),
                                                                        "path"=input$file1$datapath,
                                                                        "treatment"=paste(input$txtTreatment,collapse=","),
                                                                        "batch"=NA,
                                                                        "ngenes"=nrow(datset),
                                                                        "name"=input$NameFile1,
                                                                        "samples"=NA,
                                                                        "gene_column"=NA,
                                                                        "gene_type"=input$gene_id_name,
                                                                        "species"=input$Species,
                                                                        "columns_removed"=NA,
                                                                        "first_sample_column"=NA,
                                                                        "last_sample_column"=NA)
      metadata(metadata)
    if(is.null(actual_data_set())){
      actual_data_set(datset)
    }
    if(is.null(actual_data_set_name())){
      actual_data_set_name(input$NameFile1)
    }
    while (dev.cur() > 1) dev.off()
    graphics.off()
    
    datset
  })
  actual_data_set_excl<-reactive({
    if(!input$reload){
      inFile <- input$file1
      if(is.null(inFile)) return(NULL)
      if(input$file_nan){
        datset_name<-as.data.frame(read.table(inFile$datapath, 
                                              sep = "\t", header=FALSE,nrows=1))
        datset<-as.data.frame(read.table(inFile$datapath, 
                                         sep = "\t", header=FALSE,skip=1))
        if(length(datset_name)!=ncol(datset)){
          colnames(datset)<-c("gene_id",datset_name)
        }
        else{
          colnames(datset)<-c(datset_name)
        }
        datset$gene_id<-str_split_i(datset$gene_id, "\\.", 1)
      }
      else{
        datset<-as.data.frame(read.table(inFile$datapath, 
                                         sep = "\t", header=TRUE))
      }
    }
    else{
      oldwd<-getwd()
      setwd(input$reloadpath)
      if(input$file_nan){
        datset_name<-as.data.frame(read.table("0.tabular", 
                                              sep = "\t", header=FALSE,nrows=1))
        datset<-as.data.frame(read.table("0.tabular", 
                                         sep = "\t", header=FALSE,skip=1))
        if(length(datset_name)!=ncol(datset)){
          colnames(datset)<-c("gene_id",datset_name)
        }
        else{
          colnames(datset)<-c(datset_name)
        }
        datset$gene_id<-str_split_i(datset$gene_id, "\\.", 1)
      }
      else{
        datset<-as.data.frame(read.table("0.tabular", 
                                         sep = "\t", header=TRUE))
      }
      setwd(oldwd)
    }
    if(!is.null(input$RemoveColumns)){
      datset<-datset[,-which(colnames(datset)%in%input$RemoveColumns)]
    }
    return(datset)
  })
  observeEvent(input$load_inputs,{   
    if(!file.exists('inputs.RDS')) {return(NULL)}
    
    savedInputs <- readRDS('inputs.RDS')
    
    inputIDs      <- names(savedInputs) 
    inputvalues   <- unlist(savedInputs) 
    for (i in 1:length(savedInputs)) { 
      session$sendInputMessage(inputIDs[i],  list(value=inputvalues[[i]]) )
    }
  })
  
  observeEvent(input$save_inputs,{ 
    base::saveRDS( reactiveValuesToList(input) , file = 'inputs.RDS')
  })  
  observeEvent(input$actionButtomremovedata,{
    rdata<-raw_data()
    if(!is.null(input$RemoveColumns2)){
      Daten<-raw_data()[[input$DefineRawDataset]]
      rdata[[input$name_removed_sample]]<-Daten[,-which(colnames(Daten)%in%input$RemoveColumns2)]
      raw_data(rdata)
      metadata<-metadata()
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]]<-metadata[["raw_data"]][[input$DefineRawDataset]][["upload"]]
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["columns_removed"]]<-paste(unique(c(na.omit(metadata[["raw_data"]][[input$DefineRawDataset]][["upload"]][["columns_removed"]]),input$RemoveColumns2)),collapse=",")
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["name"]]<-input$name_removed_sample
      samples<-unlist(strsplit(metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["samples"]],","))
      treatment<-unlist(strsplit(metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["treatment"]],","))
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["treatment"]]<-paste(treatment[which(!samples%in%input$RemoveColumns2)],collapse=",")
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["samples"]]<-paste(samples[which(!samples%in%input$RemoveColumns2)],collapse=",")
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["first_sample_column"]]<-colnames(rdata[[input$name_removed_sample]])[min(which(colnames(rdata[[input$name_removed_sample]])%in%unlist(strsplit(metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["samples"]],","))))]
      metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["last_sample_column"]]<-colnames(rdata[[input$name_removed_sample]])[max(which(colnames(rdata[[input$name_removed_sample]])%in%unlist(strsplit(metadata[["raw_data"]][[input$name_removed_sample]][["upload"]][["samples"]],","))))]
      metadata(metadata)
    }
  }
  )
  observeEvent(input$actionbuttomrunnormalisation,{
    id<-showNotification(paste("Run normalisation..."),duration=30,closeButton=FALSE)
    dat_set<-raw_data()[[input$Selectrawdatanormalise]]
    mdata<-metadata()[["raw_data"]][[input$Selectrawdatanormalise]]$upload
    if(length(w<-which(metadata()[["dataset"]][["complete"]]$name==input$name_dr_batch))>0){
      showModal(modalDialog(
        title = "Error: name already assigned",
        "There is already a normalized dataset with the provided name. Please correct it before proceeding.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      # Exit the function to stop further execution
      return(NULL)
    }
    raw_dataset<-mdata$datasets[[input$Selectrawdatanormalise]]$parameter[["original.dataset"]]
    if (is.na(mdata$treatment) || length(unlist(strsplit(mdata$treatment,","))) != length(unlist(strsplit(mdata$samples, ",")))) {
      # Remove the notification
      removeNotification(id)
      
      # Show modal dialog
      showModal(modalDialog(
        title = "Error: Invalid Treatment Variable",
        "The treatment variable is missing or does not match the number of samples. Please correct it before proceeding.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      
      # Exit the function to stop further execution
      return(NULL)
    }
    dat_set<-raw_data()[[input$Selectrawdatanormalise]]
    zaehler<-0
    w1<-which(colnames(dat_set)==mdata$first_sample_column)
    w2<-which(colnames(dat_set)==mdata$last_sample_column)
    Samples<-colnames(dat_set)[w1:w2]
    td<-data.frame("dispersion estimated"=input$estimateDisp,
               "batch adjusted"= input$BatchYesNo,
               "normalisation method"=input$normMethod,
               "filter by expression"=input$filterbyExpr,
               "original dataset"=input$Selectrawdatanormalise,
               "batch method" = ifelse(input$BatchYesNo & input$normmethod=="edgeR",input$normMethodedgeR,""),
               "method"=input$normmethod,
               "inputfile"=ifelse(is.null(input$file1$name),"",input$file1$name),
               "species"=mdata$species,
               "day_running"=Sys.time())
    metadata<-metadata()
    gene_column<-metadata$raw_data[[input$Selectrawdatanormalise]]$upload$gene_column
    erg<-FALSE
    if(length(metadata$datasets)>0){
    erg<-sapply(1:length(metadata$datasets),function(z){
      if(all(td[1,1:9]==metadata$datasets[[z]]$parameter[1,1:9],na.rm=T)){
         return(TRUE)
      }
      else{
        FALSE
      }
    })
    }
    if(any(erg)){
      showModal(modalDialog(
        title = "Analysis Already Done",
        "The analysis for these parameters has already been performed.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
      return(NULL)
    }
    if(input$BatchYesNo){
      if(is.na(mdata$batch)){
        showModal(modalDialog(
          title = "Error: Invalid batch Variable",
          "The batch variable is not specified.",
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        
        # Exit the function to stop further execution
        return(NULL)
      }
      if(any(table(unlist(strsplit(mdata$batch,",")))==1)){
        showModal(modalDialog(
          title = "Error: Invalid batch Variable",
          "At least two samples for each batch level are required.",
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        # Exit the function to stop further execution
        removeNotification(id)
        return(NULL)
      }
    }
    if(input$normmethod=="edgeR"){
      Design<-model.matrix(~0+unlist(strsplit(mdata$treatment,",")))
      colnames(Design)<-sort(unique(unlist(strsplit(mdata$treatment,","))))
      rownames(Design)<-Samples
      y <- DGEList(counts = dat_set[, w1:w2], 
             gene = dat_set[, c(mdata$gene_column)],
             group = unlist(strsplit(mdata$treatment,",")))
      rownames(Design)<-rownames(y$samples)
      if(input$filterbyExpr){
        keep <- filterByExpr(y, design=Design)
        y <- y[keep, , keep.lib.sizes=FALSE]
      }
      y<-calcNormFactors(y,method=input$normMethod)
      if(input$BatchYesNo){
        id2<-showNotification(paste("Adjust for batch effect..."),duration=30,closeButton=FALSE)
        if(input$normMethodedgeR=="ComBat_seq"){
          sva_y<-try(ComBat_seq(y$counts, batch = unlist(strsplit(mdata$batch,",")),group= unlist(strsplit(mdata$treatment,","))))
        }
        if(input$normMethodedgeR=="ComBat_ref"){
          sva_y<-try(ComBat_ref(y$counts, batch = unlist(strsplit(mdata$batch,",")),group= unlist(strsplit(mdata$treatment,","))))
        }
        if(class(sva_y)[1]=="try-error"){
          showModal(modalDialog(
            title = "Batch adjustment not possible",
            "The model can not distinguish between batch and treatment effect.",
            easyClose = FALSE,
            footer = modalButton("OK")
          ))
          return(NULL)
        }
        y$counts<-sva_y
        removeNotification(id2)
      }
      if(input$estimateDisp){
        y<-estimateDisp(y,Design, robust = T)
      }
      Design_r(Design)
      desr<-design_results()
      desr[[input$name_dr_batch]]<-Design
      design_results(desr)
    }
    if(input$normmethod=="DESeq2"){
      if(input$BatchYesNo){
        col_data<-data.frame("treatment"=unlist(strsplit(mdata$treatment,",")),
                             "batch"=unlist(strsplit(mdata$batch,",")))
        y <- DESeqDataSetFromMatrix(
          countData = round(dat_set[, w1:w2],0),
          colData = col_data,
          design = ~ batch + treatment
        )
        y<-try(DESeq(y))
        if(class(y)=="try-error"){
          showModal(modalDialog(
            title = "Batch adjustment not possible",
            "The model can not distinguish between batch and treatment effect.",
            easyClose = FALSE,
            footer = modalButton("OK")
          ))
          return(NULL)
        }
      }
      else{
        col_data<-data.frame("treatment"=unlist(strsplit(mdata$treatment,",")))
        y <- DESeqDataSetFromMatrix(
          countData = round(dat_set[, w1:w2],0),
          colData = col_data,
          design = ~ treatment
        )
        y<-DESeq(y)
      }
      rownames(y)<-dat_set[[gene_column]]
    }
    first_calc(y)
    first_calc_raw(y)
    dr<-data_results()
    dr[[input$name_dr_batch]]<-y
    data_results(dr)
    metadata<-metadata()
    ##plot results
    if(class(data_results()[[input$name_dr_batch]])=="DESeqDataSet"){
      lcpm<-edgeR:::cpm(assay(data_results()[[input$name_dr_batch]],"counts"),log=T)
    }
    else{
      lcpm<-edgeR:::cpm(data_results()[[input$name_dr_batch]], log = T)
    }
    metadata[["datasets"]][[input$name_dr_batch]]<-list()
    metadata[["datasets"]][[input$name_dr_batch]][["parameter"]]=data.frame("dispersion estimated"=input$estimateDisp,
                                                                            "batch adjusted"= input$BatchYesNo,
                                                                            "normalisation method"=input$normMethod,
                                                                            "filter by expression"=input$filterbyExpr,
                                                                            "original dataset"=input$Selectrawdatanormalise,
                                                                            "batch_method" = ifelse(input$BatchYesNo & input$normmethod=="edgeR",input$normMethodedgeR,""),
                                                                            "method"=input$normmethod,
                                                                            "inputfile"=ifelse(is.null(input$file1$name),"",input$file1$name),
                                                                            "species"=mdata$species,
                                                                            "day_running"=Sys.time())
    metadata[["datasets"]][[input$name_dr_batch]][["batch_definition"]]=ifelse(input$BatchYesNo,mdata$batch,"No batch")
    metadata[["datasets"]][[input$name_dr_batch]][["treatment_definition"]]=unlist(strsplit(metadata$raw_data[[input$Selectrawdatanormalise]]$upload$treatment,","))
    if(is.null(metadata[["raw_data"]][[input$Selectrawdatanormalise]][["normalisation"]])){
      metadata[["raw_data"]][[input$Selectrawdatanormalise]][["normalisation"]]<-data.frame("normalisation_name"=input$name_dr_batch)
    }
    else{
      metadata[["raw_data"]][[input$Selectrawdatanormalise]][["normalisation"]]<-rbind(metadata[["raw_data"]][[input$Selectrawdatanormalise]][["normalisation"]],
                                                                           data.frame("normalisation_name"=input$name_dr_batch))
      
    }
    if(is.null(metadata[["dataset"]][["complete"]])){
      metadata[["dataset"]][["complete"]]<-data.frame("name"=input$name_dr_batch,"dispersion estimated"=input$estimateDisp,
                                                      "batch adjusted"= input$BatchYesNo,
                                                      "normalisation method"=input$normMethod,
                                                      "filter by expression"=input$filterbyExpr,
                                                      "original dataset"=input$Selectrawdatanormalise,
                                                      "batch_method" = ifelse(input$BatchYesNo & input$normmethod=="edgeR",input$normMethodedgeR,""),
                                                      "method"=input$normmethod,
                                                      "inputfile"=ifelse(is.null(input$file1$name),"",input$file1$name),
                                                      "species"=mdata$species,
                                                      "day_running"=Sys.time())
    }
    else{
      if(length(w<-which(metadata[["dataset"]][["complete"]]$name==input$name_dr_batch))==0){
        metadata[["dataset"]][["complete"]]<-rbind(metadata[["dataset"]][["complete"]],data.frame("name"=input$name_dr_batch,"dispersion estimated"=input$estimateDisp,
                                                                                                  "batch adjusted"= input$BatchYesNo,
                                                                                                  "normalisation method"=input$normMethod,
                                                                                                  "filter by expression"=input$filterbyExpr,
                                                                                                  "original dataset"=input$Selectrawdatanormalise,
                                                                                                  "batch_method" = ifelse(input$BatchYesNo & input$normmethod=="edgeR",input$normMethodedgeR,""),
                                                                                                  "method"=input$normmethod,
                                                                                                  "inputfile"=ifelse(is.null(input$file1$name),"",input$file1$name),
                                                                                                  "species"=mdata$species,
                                                                                                  "day_running"=Sys.time()))
      }
      else{
        metadata[["dataset"]][["complete"]][w,]<-data.frame("name"=input$name_dr_batch,"dispersion estimated"=input$estimateDisp,
                                                            "batch adjusted"= input$BatchYesNo,
                                                            "normalisation method"=input$normMethod,
                                                            "filter by expression"=input$filterbyExpr,
                                                            "original dataset"=input$Selectrawdatanormalise,
                                                            "batch_method" = ifelse(input$BatchYesNo & input$normmethod=="edgeR",input$normMethodedgeR,""),
                                                            "method"=input$normmethod,
                                                            "inputfile"=ifelse(is.null(input$file1$name),"",input$file1$name),
                                                            "species"=mdata$species,
                                                            "day_running"=Sys.time())
      }
    }
    metadata(metadata)
    if(class(data_results()[[input$name_dr_batch]])=="DESeqDataSet" & input$BatchYesNo){
      bd<-batch_adj_data()
      bd[[input$name_dr_batch]]<-removeBatchEffect(counts(data_results()[[input$name_dr_batch]]),data_results()[[input$name_dr_batch]]$batch,group=data_results()[[input$name_dr_batch]]$treatment)
      batch_adj_data(bd)
    }
    val<-NULL
    nam<-NULL
    for(i in 1:ncol(lcpm)){
      val<-c(val,lcpm[,i])
      nam<-c(nam,rep(colnames(lcpm)[i],nrow(lcpm)))
    }
    Pldat<-data.frame("name"=nam,"value"=val)
    pl<-ggplot(aes(x=nam,y=val),data=Pldat)+geom_boxplot()+theme_minimal()+xlab("sample")+ylab("log2 cpm")+
      ggtitle(paste("Normalisation for: " ,input$name_dr_batch,sep=""))
    plotdata<-plotdata()
    plotdata[["datasets"]][[input$name_dr_batch]][["normalized_data"]]<-pl
    if(class(data_results()[[input$name_dr_batch]])!="DESeqDataSet"){
      plotdata[["datasets"]][[input$name_dr_batch]][["bcv_plot"]]<-plotBCV(first_calc())
    }
    if(input$BatchYesNo){
      plotdata[["datasets"]][[input$name_dr_batch]][["pca_plot_adjusted"]]<-dimredplot_r_n_3()
    }
    else{
      plotdata[["datasets"]][[input$name_dr_batch]][["pca_plot"]]<-dimredplot_r_n_3()
    }
    plotdata(plotdata)
    removeNotification(id)
  })
  logcpm<-reactive({
    logcpm <- edgeR:::cpm(first_calc(), log = T)
  })
  norm_counts<-reactive({
    mat1<-edgeR:::cpm(first_calc(), normalized.lib.sizes = T,log=F,prior.count=0)
    for(i in 1:ncol(mat1)){
      mat1[,i]<-mat1[,i]* colSums(first_calc()$counts)[i] / 1e6
    }
    mat1
  })

  output$deg_data_var_effect<-renderUI({
    selectInput("deg_data_var_effect","Effect size variable",colnames(deg_data_upload()))
  })
  output$autosave<-renderUI({
    checkboxInput("autosave","save automatic",F)
  })
  output$Selectrawdatanormalise<-renderUI({
    selectInput("Selectrawdatanormalise","select original dataset",names(raw_data()))
  })
  output$deg_data_var_pvalue<-renderUI({
    selectInput("deg_data_var_pvalue","pvalue variable",colnames(deg_data_upload()))
  })
  output$deg_data_var_gene<-renderUI({
    selectInput("deg_data_var_gene","gene variable",colnames(deg_data_upload()))
  })
  output$name_dr_batch<-renderUI({
    nt<-names(data_results())
    name<-"dataset_1"
    zaehler<-1
    while(name %in% nt){
      zaehler<-zaehler+1
      name<-paste("dataset",zaehler,sep="_")
    }
    textInput("name_dr_batch","Name for normalized data",value=name)
  })
  output$FirstBoxplot<-renderPlot({
    boxplot(log2(first_calc()$counts))
  })
  output$HistNorm<-renderPlot({
    if(class(data_results()[[input$histnormdata]])=="DESeqDataSet"){
      lcpm<-edgeR:::cpm(assay(data_results()[[input$histnormdata]],"counts"),log=T)
    }
    else{
      lcpm<-edgeR:::cpm(data_results()[[input$histnormdata]], log = T)
    }
    val<-NULL
    nam<-NULL
    for(i in 1:ncol(lcpm)){
      val<-c(val,lcpm[,i])
      nam<-c(nam,rep(colnames(lcpm)[i],nrow(lcpm)))
    }
    Pldat<-data.frame("name"=nam,"value"=val)
    ggplot(aes(x=nam,y=val),data=Pldat)+geom_boxplot()+theme_minimal()+xlab("sample")+ylab("log2 cpm")+
      ggtitle(paste("Normalisation for: " ,input$histnormdata,sep=""))
  })
  normal_plot<-reactive({
    lcpm<-edgeR:::cpm(data_results()[[input$histnormdata]], log = T)
    val<-NULL
    nam<-NULL
    for(i in 1:ncol(lcpm)){
      val<-c(val,lcpm[,i])
      nam<-c(nam,rep(colnames(lcpm)[i],nrow(lcpm)))
    }
    Pldat<-data.frame("name"=nam,"value"=val)
    pl<-ggplot(aes(x=nam,y=val),data=Pldat)+geom_boxplot()+theme_minimal()+xlab("sample")
    return(pl)
  })

  dimredplot_r_n<-reactive({
    mdata<-metadata()[["raw_data"]][[input$DefineRawDataset]]$upload
    
    dat_set_old<-raw_data()[[input$DefineRawDataset]]
    w1<-which(colnames(dat_set_old)==mdata$first_sample_column)
    w2<-which(colnames(dat_set_old)==mdata$last_sample_column)
    name_id<-colnames(dat_set_old)[w1:w2]
    dat_set_mds_raw<-limma:::plotMDS(edgeR:::cpm(raw_data()[[input$DefineRawDataset]][,w1:w2],log=T))
    dat_set_raw<-data.frame(cbind(dat_set_mds_raw$x,dat_set_mds_raw$y))
    colnames(dat_set_raw)<-c("X","Y")
    dat_set_raw$treatment<-as.factor(unlist(strsplit(mdata$treatment,","))[])
    dat_set_raw$name_label<-name_id
    'p1 <- ggplot(data = dat_set_raw, aes(x = X, y = Y, colour = treatment, symbol = treatment, label = name_label)) +
        geom_point(aes(shape = batch), size = 3) +
        geom_line(aes(group = batch),color="black") +
        xlab(paste("first PCA (", 100 * round(dat_set_mds_raw$var.explained[1], 3), "% Variance explained)", sep = "")) +
        ylab(paste("second PCA (", 100 * round(dat_set_mds_raw$var.explained[2], 3), "% Variance explained)", sep = "")) +
        ggtitle("Without Batch correction") +
        geom_text_repel(col = "black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
    
    if(!input$add_lines_dimred){
      p1 <- ggplot(data = dat_set_raw, aes(x = X, y = Y, colour = treatment, symbol = treatment, label = name_label)) +
        geom_point(aes(shape = batch), size = 3) +
        xlab(paste("first PCA (", 100 * round(dat_set_mds_raw$var.explained[1], 3), "% Variance explained)", sep = "")) +
        ylab(paste("second PCA (", 100 * round(dat_set_mds_raw$var.explained[2], 3), "% Variance explained)", sep = "")) +
        ggtitle("Without Batch correction") +
        geom_text_repel(col = "black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
    }'
    pl<-ggplot(data=dat_set_raw,aes(x=X,y=Y,colour=treatment,symbol=treatment,label=name_label))+geom_point(size=3)+
      xlab(paste("first PCA (",100*round(dat_set_mds_raw$var.explained[1],3),"% Variance explained)",sep=""))+
      ylab(paste("second PCA (",100*round(dat_set_mds_raw$var.explained[2],3),"% Variance explained)",sep=""))+
      ggtitle("PCA raw dataset values(cpm)")+
      geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
    pl
  })
  
  dimredplot_r_n_2<-reactive({
    rdn<-metadata()$datasets[[input$histnormdata]]$parameter$original.dataset
    mdata<-metadata()[["raw_data"]][[rdn]]$upload
    
    dat_set_old<-raw_data()[[rdn]]
    w1<-which(colnames(dat_set_old)==mdata$first_sample_column)
    w2<-which(colnames(dat_set_old)==mdata$last_sample_column)
    if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" & metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted ){
      dat_set_mds<-limma:::plotMDS(batch_adj_data()[[input$histnormdata]])
    }
    else{
      dat_set_mds<-limma:::plotMDS(edgeR:::cpm(data_results()[[input$histnormdata]],log=T))
    }
    name_id<-colnames(dat_set_old)[w1:w2]
    dat_set<-data.frame(cbind(dat_set_mds$x,dat_set_mds$y),name_id)
    colnames(dat_set)<-c("X","Y","name_label")
    dat_set$treatment<-as.factor(unlist(strsplit(mdata$treatment,",")))
    if(metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted){
      dat_set_mds_raw<-limma:::plotMDS(edgeR:::cpm(raw_data()[[rdn]][,w1:w2],log=T))
      dat_set_raw<-data.frame(cbind(dat_set_mds_raw$x,dat_set_mds_raw$y))
      colnames(dat_set_raw)<-c("X","Y")
      dat_set_raw$treatment<-as.factor(unlist(strsplit(mdata$treatment,","))[])
      if(length(as.factor(unlist(strsplit(mdata$batch,","))))==nrow(dat_set_raw)){
        dat_set_raw$batch<-as.factor(unlist(strsplit(mdata$batch,",")))
      }
      else{
        dat_set_raw$batch<-"n.a."
        dat_set_raw$batch<-as.factor(unlist(strsplit(mdata$batch,",")))
      }
      dat_set_raw$name_label<-name_id
      dat_set$batch<-as.factor(unlist(strsplit(mdata$batch,",")))
      if(input$add_lines_dimred){
        p1 <- ggplot(data = dat_set_raw, aes(x = X, y = Y, colour = treatment, symbol = treatment, label = name_label)) +
          geom_point(aes(shape = batch), size = 3) +
          geom_line(aes(group = batch),color="black") +
          xlab(paste("first PCA (", 100 * round(dat_set_mds_raw$var.explained[1], 3), "% Variance explained)", sep = "")) +
          ylab(paste("second PCA (", 100 * round(dat_set_mds_raw$var.explained[2], 3), "% Variance explained)", sep = "")) +
          ggtitle("Without Batch correction") +
          geom_text_repel(col = "black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        
        p2<-ggplot(data=dat_set,aes(x=X,y=Y,colour=treatment,label=name_label))+geom_point(aes(shape=batch),size=3)+
          geom_line(aes(group = batch),color="black") +
          xlab(paste("first PCA (",100*round(dat_set_mds$var.explained[1],3),"% Variance explained)",sep=""))+
          ylab(paste("second PCA (",100*round(dat_set_mds$var.explained[2],3),"% Variance explained)",sep=""))+
          ggtitle("With Batch correction")+
          geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        pl<-p1+p2   
      }
      if(!input$add_lines_dimred){
        p1 <- ggplot(data = dat_set_raw, aes(x = X, y = Y, colour = treatment, symbol = treatment, label = name_label)) +
          geom_point(aes(shape = batch), size = 3) +
          xlab(paste("first PCA (", 100 * round(dat_set_mds_raw$var.explained[1], 3), "% Variance explained)", sep = "")) +
          ylab(paste("second PCA (", 100 * round(dat_set_mds_raw$var.explained[2], 3), "% Variance explained)", sep = "")) +
          ggtitle("Without Batch correction") +
          geom_text_repel(col = "black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        
        p2<-ggplot(data=dat_set,aes(x=X,y=Y,colour=treatment,label=name_label))+geom_point(aes(shape=batch),size=3)+
          xlab(paste("first PCA (",100*round(dat_set_mds$var.explained[1],3),"% Variance explained)",sep=""))+
          ylab(paste("second PCA (",100*round(dat_set_mds$var.explained[2],3),"% Variance explained)",sep=""))+
          ggtitle("With Batch correction")+
          geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        pl<-p1+p2
      }
    }
    if(!metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted){
      pl<-ggplot(data=dat_set,aes(x=X,y=Y,colour=treatment,symbol=treatment,label=name_label))+geom_point(size=3)+
        xlab(paste("first PCA (",100*round(dat_set_mds$var.explained[1],3),"% Variance explained)",sep=""))+
        ylab(paste("second PCA (",100*round(dat_set_mds$var.explained[2],3),"% Variance explained)",sep=""))+
        ggtitle("Without Batch correction")+
        geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
    }
    pl
  })
  dimredplot_r_n_3<-reactive({
    rdn<-metadata()$datasets[[input$name_dr_batch]]$parameter$original.dataset
    mdata<-metadata()[["raw_data"]][[rdn]]$upload
    
    dat_set_old<-raw_data()[[rdn]]
    w1<-which(colnames(dat_set_old)==mdata$first_sample_column)
    w2<-which(colnames(dat_set_old)==mdata$last_sample_column)
    if(class(data_results()[[input$name_dr_batch]])=="DESeqDataSet" & metadata()$datasets[[input$name_dr_batch]]$parameter$batch.adjusted ){
      dat_set_mds<-limma:::plotMDS(batch_adj_data()[[input$name_dr_batch]])
    }
    else{
      dat_set_mds<-limma:::plotMDS(data_results()[[input$name_dr_batch]])
    }
    name_id<-colnames(dat_set_old)[w1:w2]
    dat_set<-data.frame(cbind(dat_set_mds$x,dat_set_mds$y),name_id)
    colnames(dat_set)<-c("X","Y","name_label")
    dat_set$treatment<-as.factor(unlist(strsplit(mdata$treatment,",")))
    if(metadata()$datasets[[input$name_dr_batch]]$parameter$batch.adjusted){
      dat_set_mds_raw<-limma:::plotMDS(raw_data()[[rdn]][,w1:w2])
      dat_set_raw<-data.frame(cbind(dat_set_mds_raw$x,dat_set_mds_raw$y))
      colnames(dat_set_raw)<-c("X","Y")
      dat_set_raw$treatment<-as.factor(unlist(strsplit(mdata$treatment,","))[])
      if(length(as.factor(unlist(strsplit(mdata$batch,","))))==nrow(dat_set_raw)){
        dat_set_raw$batch<-as.factor(unlist(strsplit(mdata$batch,",")))
      }
      else{
        dat_set_raw$batch<-"n.a."
        dat_set_raw$batch<-as.factor(unlist(strsplit(mdata$batch,",")))
      }
      dat_set_raw$name_label<-name_id
      dat_set$batch<-as.factor(unlist(strsplit(mdata$batch,",")))
      if(input$add_lines_dimred){
        p1 <- ggplot(data = dat_set_raw, aes(x = X, y = Y, colour = treatment, symbol = treatment, label = name_label)) +
          geom_point(aes(shape = batch), size = 3) +
          geom_line(aes(group = batch),color="black") +
          xlab(paste("first PCA (", 100 * round(dat_set_mds_raw$var.explained[1], 3), "% Variance explained)", sep = "")) +
          ylab(paste("second PCA (", 100 * round(dat_set_mds_raw$var.explained[2], 3), "% Variance explained)", sep = "")) +
          ggtitle("Without Batch correction") +
          geom_text_repel(col = "black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        
        p2<-ggplot(data=dat_set,aes(x=X,y=Y,colour=treatment,label=name_label))+geom_point(aes(shape=batch),size=3)+
          geom_line(aes(group = batch),color="black") +
          xlab(paste("first PCA (",100*round(dat_set_mds$var.explained[1],3),"% Variance explained)",sep=""))+
          ylab(paste("second PCA (",100*round(dat_set_mds$var.explained[2],3),"% Variance explained)",sep=""))+
          ggtitle("With Batch correction")+
          geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        pl<-p1+p2   
      }
      if(!input$add_lines_dimred){
        p1 <- ggplot(data = dat_set_raw, aes(x = X, y = Y, colour = treatment, symbol = treatment, label = name_label)) +
          geom_point(aes(shape = batch), size = 3) +
          xlab(paste("first PCA (", 100 * round(dat_set_mds_raw$var.explained[1], 3), "% Variance explained)", sep = "")) +
          ylab(paste("second PCA (", 100 * round(dat_set_mds_raw$var.explained[2], 3), "% Variance explained)", sep = "")) +
          ggtitle("Without Batch correction") +
          geom_text_repel(col = "black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        
        p2<-ggplot(data=dat_set,aes(x=X,y=Y,colour=treatment,label=name_label))+geom_point(aes(shape=batch),size=3)+
          xlab(paste("first PCA (",100*round(dat_set_mds$var.explained[1],3),"% Variance explained)",sep=""))+
          ylab(paste("second PCA (",100*round(dat_set_mds$var.explained[2],3),"% Variance explained)",sep=""))+
          ggtitle("With Batch correction")+
          geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
        pl<-p1+p2
      }
    }
    if(!metadata()$datasets[[input$name_dr_batch]]$parameter$batch.adjusted){
      pl<-ggplot(data=dat_set,aes(x=X,y=Y,colour=treatment,symbol=treatment,label=name_label))+geom_point(size=3)+
        xlab(paste("first PCA (",100*round(dat_set_mds$var.explained[1],3),"% Variance explained)",sep=""))+
        ylab(paste("second PCA (",100*round(dat_set_mds$var.explained[2],3),"% Variance explained)",sep=""))+
        ggtitle("Without Batch correction")+
        geom_text_repel(col="black", box.padding = 0.5, max.overlaps = Inf)+theme_minimal()
    }
    pl
  })
  
  output$ThirdPlot<-renderPlot({
    dimredplot_r_n_2()
  })
  output$FourthPlot<-renderPlot({
    dimredplot_r_n()
  })
  output$ColumnTreatment <- renderUI({
    req(meta_data())
    selectInput("ColumnTreatment","Select the column with treatment data", choices = colnames(meta_data()),selected=ifelse("Treatment"%in%colnames(meta_data()),"Treatment",colnames(meta_data())[1]))
  })
  output$DefineRawDataset <- renderUI({
    selectInput("DefineRawDataset","Select the raw dataset", choices = names(raw_data()),selected=ifelse(is.null(input$DefineRawDataset),names(raw_data())[1],input$DefineRawDataset))%>%
      tagList(
        helpText(paste("actually ",ifelse(is.null(actual_data_set_name()),"nothing",actual_data_set_name())," is chosen.",sep=""))  
      )
  })
  observeEvent(input$ActionButtonChangeRawData,{
    actual_data_set_name(input$DefineRawDataset)
    actual_data_set(raw_data()[[input$DefineRawDataset]])
    updateSelectInput(session, "SelectedColumn",
                      choices = colnames(raw_data()[[input$DefineRawDataset]]),
                      selected= metadata()[["raw_data"]][[input$DefineRawDataset]][["upload"]]$first_sample_column
    )
    updateSelectInput(session, "SelectedColumnLast",
                      choices = colnames(raw_data()[[input$DefineRawDataset]]),
                      selected= metadata()[["raw_data"]][[input$DefineRawDataset]][["upload"]]$last_sample_column
    )
    })
  output$chooseVisseResult <- renderUI({
    selectInput("chooseVisseResult","Select the visse result", choices = names(visse_results()))
  })
  observeEvent(input$SelectedColumnLast, {
    req(input$SelectedColumnLast)
    print(input$SelectedColumnLast)  # Confirm the value updates after UI interaction
  })
  output$ColumnTreatmentName <- renderUI({
    req(meta_data())
    selectInput("ColumnTreatmentName","Select the column with sample name", choices = colnames(meta_data()),selected=ifelse("SampleName"%in%colnames(meta_data()),"SampleName",colnames(meta_data())[1]))
  })
  output$ColumnBatch <- renderUI({
    req(meta_data())
    selectInput("ColumnBatch","Select the column with batch variable", choices = colnames(meta_data()),selected=ifelse("Batch"%in%colnames(meta_data()),"Batch",colnames(meta_data())[2]))
  })
  output$SelectedColumn <- renderUI({
    selectInput("SelectedColumn","Select the column with first count data", choices = colnames(actual_data_set()),selected=ifelse(is.null(input$SelectedColumn),colnames(actual_data_set())[2],input$SelectedColumn))
  })
  output$SavePlotPath <- renderUI({
    textInput("SavePlotPath","Path to store images", getwd(),width='100%')
  })
  output$enrichedpathwayobj <- renderUI({
    selectInput("enrichedpathwayobj","Select the pathway enrichment object", choices = names(or_results()),width='100%')
  })
  
  output$ColumnSelectorEnd <- renderUI({
    # Ensure `actual_data_set()` is not NULL and has column names
    req(actual_data_set())
    req(colnames(actual_data_set()))
    # Ensure `input$SelectedColumn` exists and is valid
    if (!is.null(input$SelectedColumn) && input$SelectedColumn %in% colnames(actual_data_set())) {
      # Calculate choices for the selectInput
      available_columns <- colnames(actual_data_set())[-c(1:(which(colnames(actual_data_set()) == input$SelectedColumn)))]
      selectInput(
        inputId = "SelectedColumnLast",
        label = "Select the column with last count data",
        choices = available_columns,
        selected = ifelse(!is.null(input$SelectedColumnLast),input$SelectedColumnLast,available_columns[length(available_columns)])
      )
    }
    else if(is.null(input$SelectedColumn) & length(colnames(actual_data_set()))>2){
      # Render selectInput with a helpText
      available_columns <- colnames(actual_data_set())
      selectInput(
        inputId = "SelectedColumnLast",
        label = "Select the column with last count data",
        choices = available_columns,
        selected = ifelse(!is.null(input$SelectedColumnLast),input$SelectedColumnLast,available_columns[length(available_columns)])
      )
    }
  })
  
  output$IDToChoose <- renderUI({
    checkboxGroupInput("RemoveColumns","Select the column with data to remove", choices = colnames(actual_data_set())[which(colnames(actual_data_set())==input$SelectedColumn):which(colnames(actual_data_set())==input$SelectedColumnLast)])
  })
  output$IDToChoose2 <- renderUI({
    checkboxGroupInput("RemoveColumns2","Select the column with data to remove", choices = colnames(actual_data_set())[which(colnames(actual_data_set())==input$SelectedColumn):which(colnames(actual_data_set())==input$SelectedColumnLast)])
  })
  output$SelectedGene1 <- renderUI({
    selectInput("SelectedGene1","Select the column with gene id", choices = colnames(actual_data_set()),selected=ifelse(is.null(input$SelectedGene1),colnames(actual_data_set())[1],input$SelectedGene1))
  })
  output$histnormdata <- renderUI({
    selectInput("histnormdata","Select dataset",names(data_results()))
  })
  output$degdataname <- renderUI({
    textInput("degdataname","Name to store deg results",paste("deg_",input$deg_datasetname,sep=""))
  })
  output$namefilteredobject <- renderUI({
    textInput("namefilteredobject","Name to store filtered deg results",paste(input$degdataname2,"_p_",input$pvaluelogFC,"_logFC_",input$log2valueTopTag,sep=""),width='100%')
  })
  output$degdataname2 <- renderUI({
    selectInput("degdataname2","Choose deg result table",names(degdata()),selected=input$degdataname2)
  })
  output$degdataname3 <- renderUI({
    selectInput("degdataname3","Choose deg result table",names(degdata()),selected=input$degdataname3)
  })
  output$TFresultname <- renderUI({
    i<-1
    while(paste("TF_result",i,sep="_")%in%names(TF_results())){
      i<-i+1
    }
    textInput("TFresultname","name to store results",paste("TF_result",i,sep="_"))
  })
  output$nameorresults <- renderUI({
    textInput("nameorresults","Name to store pathway results",paste(input$degresults,"_OR_results",sep=""),width='100%')
  })
  output$namegsearesults <- renderUI({
    i<-1
    while(paste("gsea_result",i,sep="_")%in%names(gsea_results)){
      i<-i+1
    }
    textInput("namegsearesults","Name to store GSEA results",paste("gsea_result",i,sep="_"),width='100%')
  })
  output$namevisseoutput <- renderUI({
    i<-1
    while(paste("namevisseoutput",i,sep="_")%in%names(visse_results)){
      i<-i+1
    }
    textInput("namevisseoutput","Name to store vissE results",paste("vissE_result",i,sep="_"),width='100%')
  })
  output$nameGOATresults <- renderUI({
    i<-1
    while(paste("GOAT_result",i,sep="_")%in%names(gsea_results)){
      i<-i+1
    }
    textInput("nameGOATresults","Name to store GOAT results",paste("GOAT_result",i,sep="_"),width='100%')
  })
  
  output$gsea_degname<-renderUI({
    selectInput("gsea_degname","deg results to use",c(names(degdata())),width='100%')
  })
  output$GOAT_degname<-renderUI({
    selectInput("GOAT_degname","deg results to use",c(names(degdata())),width='100%')
  })
  
  output$comparedeg1<-renderUI({
    selectInput("comparedeg1","deg result 2",c(names(degdata())),width='100%')
  })
  output$comparedeg2<-renderUI({
    selectInput("comparedeg2","deg result 2",c(names(degdata())),width='100%')
  })
  output$columneffectdeg1<-renderUI({
    selectInput("columneffectdeg1","column effect strength deg 1",c(colnames(degdata()[[input$comparedeg1]])),width='100%')
  })
  output$columneffectdeg2<-renderUI({
    selectInput("columneffectdeg2","column effect strength deg 2",c(colnames(degdata()[[input$comparedeg2]])),ifelse("logFC"%in%colnames(degdata()[[input$comparedeg2]]),"logFC",colnames(degdata()[[input$comparedeg2]])[1]),width='100%')
  })
  output$columneffectdeg1<-renderUI({
    selectInput("columneffectdeg1","column effect strength deg 1",c(colnames(degdata()[[input$comparedeg1]])),ifelse("logFC"%in%colnames(degdata()[[input$comparedeg2]]),"logFC",colnames(degdata()[[input$comparedeg2]])[1]),width='100%')
  })
  output$columnsigncomparedeg2<-renderUI({
    selectInput("columnsigncomparedeg2","column significant variable deg 2",c(colnames(degdata()[[input$comparedeg2]])),ifelse("FDR"%in%colnames(degdata()[[input$comparedeg2]]),"FDR",colnames(degdata()[[input$comparedeg2]])[1]),width='100%')
  })
  output$columnsigncomparedeg1<-renderUI({
    selectInput("columnsigncomparedeg1","column significant variable deg 1",c(colnames(degdata()[[input$comparedeg1]])),ifelse("FDR"%in%colnames(degdata()[[input$comparedeg1]]),"FDR",colnames(degdata()[[input$comparedeg1]])[1]),width='100%')
  })
  
  output$columngenedeg2<-renderUI({
    selectInput("columngenedeg2","column gene variable deg 2",c(colnames(degdata()[[input$comparedeg2]])),ifelse("gene_symbol"%in%colnames(degdata()[[input$comparedeg2]]),"gene_symbol",colnames(degdata()[[input$comparedeg2]])[1]),width='100%')
  })
  output$columngenedeg1<-renderUI({
    selectInput("columngenedeg1","column gene variable deg 1",c(colnames(degdata()[[input$comparedeg1]])),ifelse("gene_symbol"%in%colnames(degdata()[[input$comparedeg1]]),"gene_symbol",colnames(degdata()[[input$comparedeg1]])[1]),width='100%')
  })
  observeEvent(input$actionbuttoncomparedeg, {
    # Debugging
    # Prepare DEG data
    deg1 <- degdata()[[input$comparedeg1]]
    deg2 <- degdata()[[input$comparedeg2]]
    deg2<-deg2[which(!duplicated(deg2[[input$columngenedeg2]])),]
    deg1<-deg1[which(!duplicated(deg1[[input$columngenedeg1]])),]
    # Remove genes without descriptions
    deg1 <- deg1[which(!is.na(deg1[, input$columngenedeg1])), ]
    deg2 <- deg2[which(!is.na(deg2[, input$columngenedeg2])), ]
    
    m_id <- match(deg1[, input$columngenedeg1], deg2[, input$columngenedeg1])
    deg1 <- deg1[!is.na(m_id), ]
    deg2 <- deg2[na.omit(m_id), ]
    
    # Define significance threshold
    pval_threshold <- input$pvalthresholdcompare
    logFCthreshold<-log2(input$logFCthresholdcompare)
    # Classify genes in DEG1
    deg1$regulation <- ifelse(deg1[, input$columnsigncomparedeg1] < pval_threshold & deg1[, input$columneffectdeg1] > logFCthreshold, "Upregulated",
                              ifelse(deg1[, input$columnsigncomparedeg1] < pval_threshold & deg1[, input$columneffectdeg1] < (-logFCthreshold), "Downregulated",
                                     "Not stat. significant"))
    
    # Classify genes in DEG2
    deg2$regulation <- ifelse(deg2[, input$columnsigncomparedeg2] < pval_threshold & deg2[, input$columneffectdeg2] > logFCthreshold, "Upregulated",
                              ifelse(deg2[, input$columnsigncomparedeg2] < pval_threshold & deg2[, input$columneffectdeg2] < (-logFCthreshold), "Downregulated",
                                     "Not stat. significant"))
    # Combine results for comparison
    comparison_df <- data.frame(
      gene = deg1[, input$columngenedeg1],
      deg1_regulation = deg1$regulation,
      deg2_regulation = deg2$regulation
    )
    
    # Scatterplot with ggplot2
    plot_data <- data.frame(
      DEG1_Effect = deg1[, input$columneffectdeg1],
      DEG2_Effect = deg2[, input$columneffectdeg2]
    )
    
    pl_scatterplot <- ggplot(plot_data, aes(x = DEG1_Effect, y = DEG2_Effect)) +
      geom_point(color = "steelblue", alpha = 0.6) +
      geom_smooth(method = "lm", color = "red", se = TRUE) +
      # Solid lines at x = 0 and y = 0
      geom_vline(xintercept = 0, linetype = "solid", color = "black", size = 1) +
      geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 1) +
      # Dotted lines at x = 1, x = -1, y = 1, and y = -1
      geom_vline(xintercept = 1, linetype = "dotted", color = "black", size = 1) +
      geom_vline(xintercept = -1, linetype = "dotted", color = "black", size = 1) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "black", size = 1) +
      geom_hline(yintercept = -1, linetype = "dotted", color = "black", size = 1) +
      labs(
        title = "Scatterplot of DEG1 vs DEG2 Effects",
        x = "Effect Size in DEG1",
        y = "Effect Size in DEG2"
      ) +
      theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(hjust = 0.5),
        panel.grid.major = element_line(color = "grey85"),
        panel.grid.minor = element_blank()
      )
    
    # Store ggplot in a reactive list
    pl <- list("scatterplot" = pl_scatterplot)
    
    # UI for plots
    output$deg_compare_plot <- renderUI({
      fixedRow(
        column(9,
               plotOutput("scatterplot_plot")
        )
      )
    })
    
    # Dynamically render the scatterplot
    output$scatterplot_plot <- renderPlot({
      pl$scatterplot
    })
    # Render the base R barplots separately
    output$deg1_barplot <- renderPlot({
      deg1_counts <- table(comparison_df$deg1_regulation,comparison_df$deg2_regulation)
      
      barplot(deg1_counts,
              beside = TRUE,
              col = c("skyblue", "gray", "tomato"),
              legend.text = TRUE,
              main = "Gene Regulation in DEG1",
              ylab = "Number of Genes",
              xlab = "Regulation Status in DEG2")
    })
    
    output$deg2_barplot <- renderPlot({
      deg2_counts <- table(comparison_df$deg2_regulation, comparison_df$deg1_regulation)
      barplot(deg2_counts,
              beside = TRUE,
              col = c("skyblue", "gray", "tomato"),
              legend.text = TRUE,
              main = "Gene Regulation in DEG2",
              ylab = "Number of Genes",
              xlab = "Regulation Status in DEG1")
    })
    
    # Add additional barplots to the UI
    output$deg_compare_barplots <- renderUI({
      tagList(
        fixedRow(
          column(6, plotOutput("deg1_barplot")),
          column(6, plotOutput("deg2_barplot"))
        )
      )
    })
  })
  output$selectgsea<-renderUI({
    selectInput("selectgsea","gsea results to use",c(names(gsea_results())),width='100%')
  })
  output$selectgoat<-renderUI({
    selectInput("selectgoat","GOAT results to use",c(names(goat_results())),width='100%')
  })
  output$selectssgsea<-renderUI({
    selectInput("selectssgsea","ssgsea results to use",c(names(ssgsea_results())),width='100%')
  })
    output$vissechooseGSEA<-renderUI({
    selectInput("vissechooseGSEA","GSEA results to use",c(names(goat_results()),names(gsea_results())),width='100%')
  })
  output$vissefiltercolumn<-renderUI({
    if(input$vissechooseGSEA%in%names(gsea_results())){
      col_name<-colnames(gsea_results()[[input$vissechooseGSEA]]@result)
    }
    if(input$vissechooseGSEA%in%names(goat_results())){
      col_name<-colnames(goat_results()[[input$vissechooseGSEA]])
    }
    selectInput("vissefiltercolumn","Column to filter for",c(col_name),ifelse("pvalue_adjust"%in%col_name,"pvalue_adjust",col_name[1]),width='100%')
  })
  output$visseeffectsize<-renderUI({
    if(input$vissechooseGSEA%in%names(gsea_results())){
      col_name<-colnames(gsea_results()[[input$vissechooseGSEA]]@result)
    }
    if(input$vissechooseGSEA%in%names(goat_results())){
      col_name<-colnames(goat_results()[[input$vissechooseGSEA]])
    }
    selectInput("visseeffectsize","Column of GSEA results",col_name,ifelse("zscore"%in%col_name,"zscore",col_name[1]),width='100%')
  })
  output$degresults<-renderUI({
    selectInput("degresults","deg results to use",c(names(degdata())),width='100%')
  })
  output$deg_datasetname <- renderUI({
    selectInput("deg_datasetname","Select normalised dataset",names(data_results()))
  })
  output$ssgsea_database <- renderUI({
    selectInput("ssgsea_database","Select normalised dataset",names(data_results()))
  })
  output$ssgsea_name <- renderUI({
    textInput("ssgsea_name","Name for saving results",paste("ssgsea_",input$ssgsea_database,sep=""))
  })
  output$SelectedGene2 <- renderUI({
    selectInput("SelectedGene2","Select the column with further gene name", choices = colnames(actual_data_set())[-which(colnames(actual_data_set())==input$SelectedGene1)])
  })
  output$chooseVisseResult <- renderUI({
    selectInput("chooseVisseResult","Select the visse result", choices = names(visse_results()))
  })
  output$chooseTFResult <- renderUI({
    selectInput("chooseTFResult","Select the TF result", choices = names(TF_results()))
  })
  output$BatchTab <- renderTable({
    batchtab_r()
  })
  batchtab_r<-eventReactive(input$actionButtom8,{
    mdata<-metadata()[["raw_data"]][[input$Selectrawdatanormalise]]$upload
    
    dat_set_old<-raw_data()[[input$Selectrawdatanormalise]]
    w1<-which(colnames(dat_set_old)==mdata$first_sample_column)
    w2<-which(colnames(dat_set_old)==mdata$last_sample_column)
    daten_out<-as.data.frame(matrix(NA,w2-w1+1,2))
    daten_out[,1]<-as.character(unlist(colnames(dat_set_old))[c(w1:w2)])
    daten_out[,2]<-unlist(strsplit(input$txtBatch,","))
    colnames(daten_out)<-c("sample","batch")
    return(daten_out)
  }
  )
  treatmenttab_r<-eventReactive(input$actionButtom7,{
    w1<-which(colnames(actual_data_set())==input$SelectedColumn)
    w2<-which(colnames(actual_data_set())==input$SelectedColumnLast)
    daten_out<-as.data.frame(matrix(NA,w2-w1+1,3))
    daten_out[,1]<-as.character(unlist(colnames(actual_data_set())[c(w1:w2)]))
    daten_out[,2]<-unlist(strsplit(input$txtTreatment,","))
    if(length(unlist(strsplit(input$txtBatch,",")))==nrow(daten_out)){
      daten_out[,3]<-unlist(strsplit(input$txtBatch,","))
      colnames(daten_out)<-c("sample","treatment","batch")
    }
    else{
      daten_out<-daten_out[,c(1:2)]
      colnames(daten_out)<-c("sample","treatment")
    }
    return(daten_out)
  })
  output$TreatmentTab <- renderTable({
    treatmenttab_r()
  })
  output$summary<-renderPrint({
    inFile <- input$file1
    if(is.null(inFile)) return(NULL)
    dat_set<-as.data.frame(read.table(inFile$datapath, 
                                      sep = "\t", header=TRUE))
  })
  output$plot<-renderPlot({
    pl_fun()
  })
  output$QCplotraw<-renderPlot({
    cpm_v<-edgeR:::cpm(raw_data()[[input$DefineRawDataset]][,-1], log = T)
    val<-NULL
    nam<-NULL
    for(i in 1:ncol(cpm_v)){
      val<-c(val,cpm_v[,i])
      nam<-c(nam,rep(colnames(cpm_v)[i],nrow(cpm_v)))
    }
    Pldat<-data.frame("name"=nam,"value"=val)
    print(ggplot(aes(x = nam, y = val), data = Pldat) +
      geom_boxplot() +
      theme_minimal() +
      xlab("Sample") +
      ylab("Log2 CPM") +
      ggtitle(paste("Normalisation for: ", input$DefineRawDataset, sep = "")) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1)
      ))
  })
  output$text<-DT::renderDataTable({
    if(input$tableshow=='normalized log cpm'){
      if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" & metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted ){
        return(as.data.frame(cbind(rownames(data_results()[[input$histnormdata]]),edgeR:::cpm(batch_adj_data()[[input$histnormdata]], log = T))))
      }
      else if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" ){
        return(as.data.frame(cbind(rownames(assays(data_results()[[input$histnormdata]])[[1]]),edgeR:::cpm(assays(data_results()[[input$histnormdata]])[[1]]))))
      }
      else{
        return(as.data.frame(cbind(data_results()[[input$histnormdata]]$gene,edgeR:::cpm(data_results()[[input$histnormdata]], log = T))))
      }
    }
    if(input$tableshow=='normalized'){
      if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" & metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted ){
        return(as.data.frame(cbind(rownames(data_results()[[input$histnormdata]]),batch_adj_data()[[input$histnormdata]])))
      }
      else if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" ){
        return(as.data.frame(cbind(rownames(assays(data_results()[[input$histnormdata]])[[1]]),edgeR:::cpm(assays(data_results()[[input$histnormdata]])[[1]]))))
      }
      else{
        return(as.data.frame(cbind(data_results()[[input$histnormdata]]$gene,data_results()[[input$histnormdata]]$counts)))
      }
    }
    if(input$tableshow=='raw'){
      w1<-which(colnames(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]])==metadata()[["raw_data"]][[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]]$upload$first_sample_column)
      w2<-which(colnames(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]])==metadata()[["raw_data"]][[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]]$upload$last_sample_column)
      w3<-which(colnames(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]])==metadata()[["raw_data"]][[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]]$upload$gene_column)
      return(as.data.frame(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]][,c(w3,w1:w2)]))
    }
  })
  glmQLFTest_r<-reactive({
    #I want to check if all elements of the contrast are >0 and otherwise remove these in the first_calc object
    y<-data_results()[[input$deg_datasetname]]
    Design<-design_results()[[input$deg_datasetname]]
    contrast<-as.numeric(unlist(strsplit(input$txtContrast,",")))
    if(class(y)=="DESeqDataSet"){
      glmQLFTestfit <- results(y, contrast = c("treatment", levels(y$treatment)[2], levels(y$treatment)[1]))
      glmQLFTestfit$genes<-rownames(glmQLFTestfit)
    }
    else if(class(y)=="DGEList"){
      if(any(contrast==0)){
        Design<-Design[,contrast!=0]
        Design<-Design[rowSums(Design)>0,]
        y_disp<-estimateDisp(y$counts[,colnames(y$counts)%in%rownames(Design)],design=Design,prior.df=NULL,robust=T)
        y$trended.dispersion<-y_disp$trended.dispersion
        contrast<-contrast[!contrast==0]
      }
      if(input$exactorclassic=="exact"){
        glmQLFTestfit<-exactTest(y)
      }
      else{
        glmQLFTestfit<-glmQLFTest(fit <- glmQLFit(y$counts[,colnames(y$counts)%in%rownames(Design)], Design, robust=TRUE,legacy=FALSE,dispersion=y$trended.dispersion),
                                  contrast = contrast)
        #add y$genes$genes as first column for glmQLFTestfit$table
        glmQLFTestfit$genes<-data.frame("genes"=y$genes$genes)
      }
    }
    gq<-glmQLFTestfit_l()
    gq[[input$degdataname]]<-glmQLFTestfit
    glmQLFTestfit_l(gq)
    glmQLFTestfit
  })
  
  
  observeEvent(input$SavefilteredObject,{
    metadata<-metadata()
    erg<-FALSE
    if(length(which(metadata$deg$complete$filtering=="Yes"))>0 & length(which(metadata[["deg"]][["complete"]]$name==input$degdataname2))>0){
      td<-metadata[["deg"]][["complete"]][which(metadata[["deg"]][["complete"]]$name==input$degdataname2),]
      td$name<-input$namefilteredobject
      td$filtering<-"Yes"
      td$original_deg<-input$degdataname2
      td$filtering_pvalue<-input$pvaluelogFC
      td$filtering_logFC<-input$log2valueTopTag
      erg<-sapply(which(metadata$deg$complete$filtering=="Yes"),function(z){
        if(all(is.na(td[1,2:9])==is.na(metadata$deg$complete[z,2:9]))){
          if(all(na.omit(td[1,2:9])==na.omit(metadata$deg$complete[z,2:9]))){
            return(TRUE)
          }
          else{
            FALSE
          }
        }
        else{
          FALSE
        }
      })
    }
    if(any(erg)){
      showModal(modalDialog(
        title = "Analysis Already Done",
        "The analysis for these parameters has already been performed.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
    }
    else{
    tT<-degdata()[[input$degdataname2]]
    if(length(tT)==0){
      "No DEG calculated yet."
    }
    else{
      if(is.null(metadata()[["deg"]][[input$degdataname2]]$uploaded.dataset)){
        if(input$toptagporfdr=="pvalue"){
          tT<-tT %>%
            data.frame() %>%
            dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
            dplyr::filter(PValue<input$pvaluelogFC)
        }
        if(input$toptagporfdr=="FDR"){
          tT<-tT %>%
            data.frame() %>%
            dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
            dplyr::filter(FDR<input$pvaluelogFC)
        }
      }
      if(!is.null(metadata()[["deg"]][[input$degdataname2]]$uploaded.dataset)){
        tT<-tT %>%
          data.frame() %>%
          dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(PValue<input$pvaluelogFC)
      }
      deg<-degdata()
      deg[[input$namefilteredobject]]<-tT
      degdata(deg)
      metadata<-metadata()
      metadata[["deg"]][[input$namefilteredobject]]<-metadata()[["deg"]][[input$degdataname2]]
      metadata[["deg"]][[input$namefilteredobject]]$filtering_pvalue<-input$pvaluelogFC
      metadata[["deg"]][[input$namefilteredobject]]$filtering_logFC<-input$log2valueTopTag
      metadata[["deg"]][[input$namefilteredobject]]$original_deg<-input$degdataname2
      metadata[["deg"]][[input$namefilteredobject]]$filtering<-"Yes"

      if(length(w<-which(metadata[["deg"]][["complete"]]$name==input$namefilteredobject))>0){
        metadata[["deg"]][["complete"]]$filtering[w]<-"Yes"
        metadata[["deg"]][["complete"]]$filtering_pvalue[w]<-input$pvaluelogFC
        metadata[["deg"]][["complete"]]$filtering_logFC[w]<-input$log2valueTopTag
        metadata[["deg"]][["complete"]]$original_deg[w]<-input$degdataname2
      }
      else{
        metadata[["deg"]][["complete"]]<-rbind(metadata[["deg"]][["complete"]],metadata[["deg"]][["complete"]][which(metadata[["deg"]][["complete"]]$name==input$degdataname2),])
        metadata[["deg"]][["complete"]]$name[nrow(metadata[["deg"]][["complete"]])]<-input$namefilteredobject
        metadata[["deg"]][["complete"]]$filtering[nrow(metadata[["deg"]][["complete"]])]<-"Yes"
        metadata[["deg"]][["complete"]]$filtering_pvalue[nrow(metadata[["deg"]][["complete"]])]<-input$pvaluelogFC
        metadata[["deg"]][["complete"]]$filtering_logFC[nrow(metadata[["deg"]][["complete"]])]<-input$log2valueTopTag
        metadata[["deg"]][["complete"]]$original_deg[nrow(metadata[["deg"]][["complete"]])]<-input$degdataname2
      }
      norm_dataset<-metadata$deg[[input$degdataname2]]$normalized.dataset
      raw_dataset<-metadata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
      if(is.null(metadata[["raw_data"]][[raw_dataset]][["filtering"]])){
        metadata[["raw_data"]][[raw_dataset]][["filtering"]]<-data.frame("filtering_name"=input$namefilteredobject)
      }
      else{
        metadata[["raw_data"]][[raw_dataset]][["filtering"]]<-rbind(metadata[["raw_data"]][[raw_dataset]][["filtering"]],
                                                                             data.frame("filtering_name"=input$namefilteredobject))
        
      }
      metadata(metadata)
    }
    }
  })
  volcano_pl_r_1<-observeEvent(input$actionButtom2,{
    mdata<-metadata()
    norm_dataset<-mdata$deg[[input$degdataname2]]$normalized.dataset
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    if(mdata$deg[[input$degdataname2]]$filtering=="Yes"){
      glmQLFTest<-glmQLFTestfit_l()[[mdata$deg[[input$degdataname2]]$original_deg]]
    }
    else{
      glmQLFTest<-glmQLFTestfit_l()[[input$degdataname2]]
    }
    if(class(glmQLFTest)=="DESeqResults"){
      topt<-as.data.frame(glmQLFTest)[which(as.data.frame(glmQLFTest)$genes%in%degdata()[[input$degdataname2]]$genes),]
      topt<-topt[which(!is.na(topt$padj)),]
      colnames(topt)[c(1,2,5,6,7)]<-c("genes","logFC","PValue","FDR","baseMean")
      topt[,c(1,7)]<-topt[,c(7,1)]
    }
    else{
      topt<-topTags(glmQLFTest,input$TopTagN)[which(as.data.frame(topTags(glmQLFTest,input$TopTagN))$genes%in%degdata()[[input$degdataname2]]$genes),] %>%
        data.frame()
    }
    topt$genes<-str_split_i(topt$genes, "\\.", 1)
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENTREZID"){
        d <- topt$genes %>%
          bitr(.,fromType = "ENTREZID", toType = c("SYMBOL"),
               OrgDb = org.Hs.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
        d <- topt$genes %>%
          bitr(.,fromType = "ENSEMBL", toType = c("SYMBOL"),
               OrgDb = org.Hs.eg.db)
        
      }
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENTREZID"){
        d <- topt$genes %>%
          bitr(.,fromType = "ENTREZID", toType = c("SYMBOL"),
               OrgDb = org.Mm.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
        d <- topt$genes %>%
          bitr(.,fromType = "ENSEMBL", toType = c("SYMBOL"),
               OrgDb = org.Mm.eg.db)
      }
    }
    colnames(topt)[1]<-"gene_id"
    if(input$toptagporfdr=="pvalue"){
      topt <- topt %>% mutate(DEG = ifelse(PValue < input$pvaluelogFC & abs(logFC) > log2(input$log2valueTopTag), 
                                           ifelse(logFC > log2(input$log2valueTopTag), "Up", "Down"), "Non-DE")) 
    }
    if(input$toptagporfdr=="FDR"){
      topt <- topt %>% mutate(DEG = ifelse(FDR < input$pvaluelogFC & abs(logFC) > log2(input$log2valueTopTag), 
                                           ifelse(logFC > log2(input$log2valueTopTag), "Up", "Down"), "Non-DE")) 
    }
    topt$DEG <- factor(topt$DEG, levels = c("Non-DE","Up", "Down"))
    VP_ds <- topt
    N <- input$NumberTopGeneVolcano
    if(input$toptagporfdr=="pvalue"){
      top_genes <- VP_ds %>%
        arrange(PValue)%>%
        dplyr::slice(1:N)%>% 
        pull(gene_id)
      # VP_ds$DEG  <- ifelse(VP_ds$PValue<0.05 & abs(VP_ds$logFC)>log2(1.5),
      #                                 ifelse(VP_ds$logFC > log2(1.5),'Up','Down'),'Non-DE')
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type!="SYMBOL"){
        if(input$textlabelvolcano & input$TopGenesOrLabel){
          top_genes<-d[which(d$SYMBOL%in%unlist(strsplit(input$TextvolcanoLabel,split=","))),1]
        }
        VP_ds$gene_id[which(top_genes%in%d[,1])]<-d$SYMBOL[which(d[,1]%in%top_genes)]
        VP_ds$gene_id[!which(top_genes%in%d[,1])]<-""
        top_genes[which(top_genes%in%d[,1])]<-d$SYMBOL[which(d[,1]%in%top_genes)]
      }
      else{
        if(input$textlabelvolcano & input$TopGenesOrLabel){
          top_genes<-unlist(strsplit(input$TextvolcanoLabel,split=","))
        }
      }
      VP_ds <- VP_ds %>% mutate (Label=ifelse(gene_id %in% top_genes, gene_id, ""))
      if(input$manuallyvolcanoplot){
        pl<-eval(parse(text=input$ggplotcodevolanco))
      }
      else{
        pl<-ggplot2::ggplot(VP_ds, aes(x=logFC, y=-log10(PValue), label=Label))+
          geom_point(aes(color=DEG), 
                     alpha=0.5, 
                     size=2.5, 
                     shape=20) + 
          theme_bw()+
          scale_color_manual(values =c("black","red4", "darkblue")) +
          labs(x="log2 [fold change]",
               y="-log10 [p-value]",
               title="Volcano-Plot") +
          geom_hline(yintercept = -log10(input$pvaluelogFC), 
                     lty=4,col="black",
                     lwd=0.75) +
          geom_vline(xintercept = c(-log2(input$log2valueTopTag), 
                                    log2(input$log2valueTopTag)), 
                     lty=4,col="black",
                     lwd=0.75)+
          theme(plot.title = element_text(hjust = 0.5, size = 24),
                legend.position = "right",
                panel.grid=element_blank(), 
                legend.title=element_text(size=16,face="bold"),
                legend.text= element_text(size=16,face="bold"),
                axis.title = element_text(size = 18,face="bold"), 
                axis.text = element_text(size = 16,face="bold"))
        if(input$textlabelvolcano){
          pl<-pl+geom_text_repel(col="blue", box.padding = 0.5, max.overlaps = Inf)
        }
      }
    }
    if(input$toptagporfdr=="FDR"){
      top_genes <- VP_ds %>%
        arrange(FDR)%>%
        dplyr::slice(1:N)%>% 
        pull(gene_id)
      # VP_ds$DEG  <- ifelse(VP_ds$PValue<0.05 & abs(VP_ds$logFC)>log2(1.5),
      #                                 ifelse(VP_ds$logFC > log2(1.5),'Up','Down'),'Non-DE')
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type!="SYMBOL"){
        if(input$textlabelvolcano & input$TopGenesOrLabel){
          top_genes<-d[which(d$SYMBOL%in%unlist(strsplit(input$TextvolcanoLabel,split=","))),1]
        }
        m_id <- match(top_genes,VP_ds$gene_id)
        m_id2 <- match(top_genes,d[,1])
        VP_ds$gene_id[m_id]<-d$SYMBOL[m_id2]
        VP_ds$gene_id[-c(m_id)]<-""
        top_genes<-d$SYMBOL[m_id2]
      }
      else{
        if(input$textlabelvolcano & input$TopGenesOrLabel){
          top_genes<-unlist(strsplit(input$TextvolcanoLabel,split=","))
        }
      }
      VP_ds <- VP_ds %>% mutate (Label=ifelse(gene_id %in% top_genes, gene_id, ""))
      if(input$manuallyvolcanoplot){
        pl<-eval(parse(text=input$ggplotcodevolanco))
      }
      else{
        pl<-ggplot2::ggplot(VP_ds, aes(x=logFC, y=-log10(FDR), label=Label))+
          geom_point(aes(color=DEG), 
                     alpha=0.5, 
                     size=2.5, 
                     shape=20) + 
          theme_bw()+
          scale_color_manual(values =c("darkgrey","red4", "darkblue")) +
          labs(x="log2 [fold change]",
               y="-log10 [FDR-value]",
               title="Volcano-Plot") +
          geom_hline(yintercept = -log10(input$pvaluelogFC), 
                     lty=4,col="black",
                     lwd=0.75) +
          geom_vline(xintercept = c(-log2(input$log2valueTopTag), 
                                    log2(input$log2valueTopTag)), 
                     lty=4,col="black",
                     lwd=0.75)+
          theme(plot.title = element_text(hjust = 0.5, size = 24),
                legend.position = "right",
                panel.grid=element_blank(), 
                legend.title=element_text(size=16,face="bold"),
                legend.text= element_text(size=16,face="bold"),
                axis.title = element_text(size = 18,face="bold"), 
                axis.text = element_text(size = 16,face="bold"))
        if(input$textlabelvolcano){
          pl<- pl + geom_text_repel(col="black", box.padding = 0.5,max.overlaps = Inf)
        }
      }
    }
    if(input$SelectXlimVolcano){
      pl<-pl+xlim(input$XminVolcano,input$XmaxVolcano)
    }
    pl_list<-list()
    pl_list[[1]]<-pl
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      volcano_name<-"volcano"
      if(paste("volcano",input$TypePlotSave,sep=".")%in%list.files()){
        volcano_nr(volcano_nr()+1)
        volcano_name<-paste("volcano",volcano_nr(),sep="_")
      }
      if(input$TypePlotSave=="pdf"){
        pdf(paste(volcano_name,".pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste(volcano_name,".jpeg",sep=""),width=input$widthv,height=input$heightv)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste(volcano_name,".bmp",sep=""),width=input$widthv,height=input$heightv)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste(volcano_name,".tiff",sep=""),width=input$widthv,height=input$heightv)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    volcano_pl_r(pl)
    plotdata<-plotdata()
    plotdata[["deg"]][[input$degdataname2]][["Volcano"]]<-pl
    plotdata(plotdata)
    output$volcano_pl <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotvo", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotvo", i)]] <- renderPlot({
        print(pl_list[[i]])
      }, height = input$heightv, width = input$widthv)
    })
    pl
  })

  observeEvent(input$update_barplots, {
    mdata<-metadata()
    norm_dataset<-mdata$deg[[input$degdataname2]]$normalized.dataset
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    genes_use<-unlist(strsplit(input$txtBarplot,","))
    trt<-unlist(strsplit(mdata$raw_data[[raw_dataset]]$upload$treatment,","))
    deg_res<-degdata()[[input$degdataname2]]
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
      erg<-try(deg_res$genes %>%
                 bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                      OrgDb = org.Hs.eg.db),silent=TRUE)
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
      erg<-try(deg_res$genes %>%
                 bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                      OrgDb = org.Mm.eg.db),silent=TRUE)
    }
    w_1<-match(genes_use,deg_res$gene_symbol)
    genes_use<-genes_use[which(!is.na(w_1))]
    if(length(genes_use)==0){
      showModal(modalDialog(
        title = "No genes mapped",
        "There are no genes belonging to the provided gene type, please check the gene names.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      # Exit the function to stop further execution
      return(NULL)
    }
    w_1<-na.omit(w_1)
      if(class(data_results()[[norm_dataset]])=="DESeqDataSet" & metadata()$datasets[[norm_dataset]]$parameter$batch.adjusted ){
        daten<-as.data.frame(cbind(rownames(data_results()[[norm_dataset]]),batch_adj_data()[[norm_dataset]]))
        colnames(daten)[1]<-"genes"
      }
      else if(class(data_results()[[norm_dataset]])=="DESeqDataSet"){
        daten<-as.data.frame(cbind(rownames(assays(data_results()[[norm_dataset]])[[1]]),assays(data_results()[[norm_dataset]])[[1]]))
        colnames(daten)[1]<-"genes"
      }
      else{
        daten<-as.data.frame(cbind(data_results()[[norm_dataset]]$genes,data_results()[[norm_dataset]]$counts))
      }
    w_2<-NULL
    for(i in genes_use){
      w<-which(erg$SYMBOL==i)
      if(is.na(erg[w,1]))next
      w_2<-c(w_2,which(daten$genes==erg[w,1]))
    }
    daten<-daten[,-1]
    pl_list<-list()
    zaehler<-0
    barplot_gene_names(genes_use)
    for(i in 1:length(genes_use)){
      if(is.na(w_1[i]))next
      zaehler<-zaehler+1
      pvalue<-round(deg_res$FDR[w_1[i]],4)
      pvalue<-as.character(ifelse(pvalue==0,"< 0.001",pvalue))
      pl_daten<-data.frame("value"=as.numeric(daten[w_2[i],]),"treatment"=trt)
      flogfc<-mean(as.numeric(daten[w_2[i],which(trt==min(trt))]))/mean(as.numeric(daten[w_2[i],which(trt!=min(trt))]))
      pl_mean_daten<-data.frame("group"=names(tapply(pl_daten$value,pl_daten$treatment,mean)),"value"=as.numeric(tapply(pl_daten$value,pl_daten$treatment,mean)))
      if(input$manuallybarplot){
        pl_list[[zaehler]]<-eval(parse(text=input$ggplotcodebarplot))
        
      }
      else{
        if(input$barplotmethod=="barplot"){
          pl_list[[zaehler]]<-ggplot(pl_daten, aes(x = treatment, y = value)) +
            geom_bar(data=pl_mean_daten,aes(x=group,y=value),width=0.2,stat = "identity", colour = "grey", alpha = 0.8,fill="grey") +
            geom_point(position = position_jitter(width = 0.05),cex=3)+
            labs(x = "Groups",
                 y = genes_use[i])+
            ylim(0-0.05,max(pl_daten$value)+(max(pl_daten$value)-min(pl_daten$value))*0.05)+
            theme_minimal()+
            theme(axis.title = element_text(size = 20), 
                  axis.text = element_text(size = 16))
        }
        if(input$barplotmethod=="boxplot"){
          pl_list[[zaehler]]<-ggplot(pl_daten, aes(x = treatment, y = value)) +
            geom_boxplot(outlier.shape=NA) +
            geom_point(position = position_jitter(width = 0.15),cex=3)+
            labs(x = "Groups",
                 y = genes_use[i])+
            ylim(0-0.05,max(pl_daten$value)+(max(pl_daten$value)-min(pl_daten$value))*0.05)+
            theme_minimal()+
            theme(axis.title = element_text(size = 20), 
                  axis.text = element_text(size = 16))
        }
        if(input$barplotmethod=="violinplot"){
          pl_list[[zaehler]]<-ggplot(pl_daten, aes(x = treatment, y = value)) +
            geom_violin() +
            geom_point(position = position_jitter(width = 0.05),cex=3)+
            labs(x = "Groups",
                 y = genes_use[i])+
            ylim(0-0.05,max(pl_daten$value)+(max(pl_daten$value)-min(pl_daten$value))*0.05)+
            theme_minimal()+
            theme(axis.title = element_text(size = 20), 
                  axis.text = element_text(size = 16))
        }
        if(input$barplot_add_pvalue){
          pl_list[[zaehler]]<-pl_list[[zaehler]] +
            annotate("text", x = 1.5, y = max(pl_daten$value)+(max(pl_daten$value)-min(pl_daten$value))*0.05, label = sprintf("p-value: %.8s", pvalue),
                     vjust = 1, size = 8,fontface="bold")
        }
      }
    }
    barplot_genes(pl_list)
    output$BarplotOutput <- renderUI({
      # Create a tagList to render multiple ggplots
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("barplot", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("barplot", i)]] <- renderPlot({
        pl_list[[i]]}
        ,height = input$heightb, width = input$widthb)
    })
  })
  
  observeEvent(input$Adddegobject,{
    deg<-degdata()
    deg[[input$NameDegAddObject]]<-deg_data_upload()[,c(input$deg_data_var_gene,input$deg_data_var_effect,input$deg_data_var_pvalue)]
    colnames(deg[[input$NameDegAddObject]])<-c("genes","logFC","PValue")
    degdata(deg)
    metadata<-metadata()
    metadata[["datasets"]][[paste("upload",input$NameDegAddObject,sep="_")]]<-data.frame("way"="uploaded dataset",
                                                                  "inputfile"="uploaded")
    metadata[["deg"]][[input$NameDegAddObject]]<-data.frame("uploaded dataset"=TRUE,
                                                       "filtering"="no",
                                                       "filtering_pvalue"=NA,
                                                       "filtering_logFC"=NA,
                                                       "method"=NA,
                                                       "statistical_method"=NA)
    if(is.null(metadata[["deg"]][["complete"]])){
      metadata[["deg"]][["complete"]]<-data.frame("name"=input$NameDegAddObject,
                                                  "normalized dataset"=NA,
                                                  "filtering"="no",
                                                  "filtering_pvalue"=NA,
                                                  "filtering_logFC"=NA,
                                                  "method"=NA,
                                                  "statistical_method"=NA)
    }
    else{
      if(length(w<-which(metadata[["deg"]][["complete"]]$name==input$NameDegAddObject))>0){
        metadata[["deg"]][["complete"]][w,]<-c("name"=input$NameDegAddObject,
                                               "normalized dataset"=NA,
                                               "filtering"="no",
                                               "filtering_pvalue"=NA,
                                               "filtering_logFC"=NA,
                                               "method"=NA,
                                               "statistical_method"=NA)
      }
      else{
        metadata[["deg"]][["complete"]]<-rbind(metadata[["deg"]][["complete"]],data.frame("name"=input$NameDegAddObject,
                                                                                          "normalized dataset"=NA,
                                                                                          "filtering"="no",
                                                                                          "filtering_pvalue"=NA,
                                                                                          "filtering_logFC"=NA,
                                                                                          "method"=NA,
                                                                                          "statistical_method"=NA))
      }
    }
    #xxx
    metadata(metadata)
  })
  observeEvent(input$actionButtom1,{
    mdata<-metadata()
    norm_dataset<-mdata$deg[[input$degdataname2]]$normalized.dataset
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    w1<-which(colnames(raw_data()[[raw_dataset]])==mdata$raw_data[[raw_dataset]]$upload$first_sample_column)
    w2<-which(colnames(raw_data()[[raw_dataset]])==mdata$raw_data[[raw_dataset]]$upload$last_sample_column)
    dat_set_names<-colnames(raw_data()[[raw_dataset]])[w1:w2]
    treatment<-mdata$raw_data[[raw_dataset]]$upload$treatment
    if(mdata$deg[[input$degdataname2]]$filtering=="Yes"){
      glmQLFTest<-glmQLFTestfit_l()[[mdata$deg[[input$degdataname2]]$original_deg]]
    }
    else{
      glmQLFTest<-glmQLFTestfit_l()[[input$degdataname2]]
    }
    n_genes<-ifelse(input$ShowAllGenesHeat,1000000,input$TopTagNH)
    if(input$toptagporfdr=="pvalue"){
      if(class(glmQLFTest)=="DESeqResults"){
        topt <- glmQLFTest %>%
          data.frame() %>%
          dplyr::filter(log2FoldChange > log2(input$log2valueTopTag) | log2FoldChange < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(padj < input$pvaluelogFC) %>%
          arrange(pvalue)
        topt$genes<-rownames(topt)
        topt<-topt[which(topt$genes%in%degdata()[[input$degdataname2]]$genes),] %>%
        slice_head(n = n_genes)
        colnames(topt)[c(1,2,5,6,7)]<-c("genes","logFC","PValue","FDR","baseMean")
        topt[,c(1,7)]<-topt[,c(7,1)]
      }
      else{
      topt<-topTags(glmQLFTest)[which(topTags(glmQLFTest)%in%degdata()[[input$degdataname2]]$genes),]%>%
        data.frame() %>%
        dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
        dplyr::filter(PValue<input$pvaluelogFC)
      topt<-topTags(glmQLFTest, n = n_genes) 
      }
    }
    if(input$toptagporfdr=="FDR"){
      if(class(glmQLFTest)=="DESeqResults"){
        topt<-as.data.frame(glmQLFTest)
        topt<-topt[which(!is.na(topt$padj)),]
        topt <- topt%>%
          data.frame() %>%
          dplyr::filter(log2FoldChange > log2(input$log2valueTopTag) | log2FoldChange < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(padj < input$pvaluelogFC) %>%
          arrange(pvalue)
        topt<-topt[which(topt$genes%in%degdata()[[input$degdataname2]]$genes),] %>%
          slice_head(n = n_genes)
        colnames(topt)[c(1,2,5,6,7)]<-c("genes","logFC","PValue","FDR","baseMean")
        topt[,c(1,7)]<-topt[,c(7,1)]
        }
      else{
        topt<-topTags(glmQLFTest,100000)[which(as.data.frame(topTags(glmQLFTest,100000))$genes%in%degdata()[[input$degdataname2]]$genes),]%>%
          data.frame() %>%
          dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(PValue<input$pvaluelogFC) %>%
          slice_head(n = n_genes)
      }
    }
    rdn<-metadata()$deg[[input$degdataname2]][["normalized.dataset"]]
    if(class(glmQLFTest)=="DESeqResults"){
      if(!metadata()$datasets[[rdn]]$parameter$batch.adjusted){
        odn<-metadata()$datasets[[rdn]]$parameter$original.dataset
        c1<-which(colnames(raw_data()[[odn]])==metadata()[["raw_data"]][[odn]]$upload$first_sample_column)
        c2<-which(colnames(raw_data()[[odn]])==metadata()[["raw_data"]][[odn]]$upload$last_sample_column)
        cn<-colnames(raw_data()[[odn]])[c1:c2]
        if(any(raw_data()[[odn]][,cn]<0)){
          showModal(modalDialog(
            title = "Negative values in data",
            "There are negative values in your data. Can't create heatmap",
            easyClose = TRUE,
            footer = modalButton("Close")
          ))
          removeNotification(id)
          # Exit the function to stop further execution
          return(NULL)
        }
        RoraKO.heatmap<-cbind(raw_data()[[odn]][,cn]%>%edgeR:::cpm(log=T)%>%as.data.frame()
                              ,raw_data()[[odn]][,metadata()[["raw_data"]][[odn]]$upload$gene_column])
        colnames(RoraKO.heatmap)[ncol(RoraKO.heatmap)]<-"genes"
        dat_set_names<-colnames(RoraKO.heatmap)[-c(ncol(RoraKO.heatmap))]
      }
      else{
        RoraKO.heatmap<-cbind(batch_adj_data()[[metadata()$deg[[input$degdataname2]][["normalized.dataset"]]]]%>%edgeR:::cpm(log=T)%>%as.data.frame(),
                              rownames(batch_adj_data()[[metadata()$deg[[input$degdataname2]][["normalized.dataset"]]]]))
        colnames(RoraKO.heatmap)[ncol(RoraKO.heatmap)]<-"genes"
        dat_set_names<-colnames(RoraKO.heatmap)[-c(ncol(RoraKO.heatmap))]
      }
    }
    if(class(glmQLFTest)!="DESeqResults"){
      if(any(data_results()[[metadata()$deg[[input$degdataname2]]$normalized.dataset]][["counts"]]<0)){
        showModal(modalDialog(
          title = "Negative values in data",
          "There are negative values in your data. Can't create heatmap",
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        removeNotification(id)
        # Exit the function to stop further execution
        return(NULL)
      }
      logcpm <- edgeR:::cpm(data_results()[[metadata()$deg[[input$degdataname2]]$normalized.dataset]], log = T)
      RoraKO.heatmap <- as.data.frame(cbind(logcpm,data_results()[[metadata()$deg[[input$degdataname2]]$normalized.dataset]]$gene)) 
      colnames(RoraKO.heatmap)[ncol(RoraKO.heatmap)]<-"genes"
      dat_set_names<-colnames(RoraKO.heatmap)[-c(ncol(RoraKO.heatmap))]
    }
    row.names(RoraKO.heatmap)<-RoraKO.heatmap$genes
    w<-which(colnames(RoraKO.heatmap)%in%dat_set_names)
    dat_pl<-pheatmap:::scale_rows(RoraKO.heatmap[,w])
    if(input$chooseHeatman){
      if(input$typeHeatmap!="SYMBOL" |(input$typeHeatmap=="SYMBOL" & mdata$raw_data[[raw_dataset]]$upload$gene_type=="SYMBOL")){
        row.names(RoraKO.heatmap)<-RoraKO.heatmap$genes
        w1<-1
        w2<-ncol(RoraKO.heatmap)-1
        dat_pl<-pheatmap:::scale_rows(RoraKO.heatmap[which(RoraKO.heatmap$genes%in%unlist(strsplit(input$txtHeatmap,","))),w])
      }
      else{
        if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
          erg<-try(RoraKO.heatmap$genes %>%
                     bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                          OrgDb = org.Hs.eg.db),silent=TRUE)
        }
        if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
          erg<-try(RoraKO.heatmap$genes %>%
                     bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                          OrgDb = org.Mm.eg.db),silent=TRUE)
        }
        #row.names(RoraKO.heatmap)<-RoraKO.heatmap$
        w1<-1
        w2<-ncol(RoraKO.heatmap)-1
        if(input$typeHeatmap=="SYMBOL"){
          w_id<-unlist(lapply(unlist(strsplit(input$txtHeatmap,",")),function(x) which(erg$SYMBOL==x)))
        }
        if(input$typeHeatmap=="ENSEMBL"){
          w_id<-unlist(lapply(unlist(strsplit(input$txtHeatmap,",")),function(x) which(erg$ENSEMBL==x)))
        }
        if(input$typeHeatmap=="ENTREZID"){
          w_id<-unlist(lapply(unlist(strsplit(input$txtHeatmap,",")),function(x) which(erg$ENTREZID==x)))
        }
        nval<-unlist(lapply(erg[w_id,1],function(x)which(RoraKO.heatmap$genes==x)))
        dat_pl<-pheatmap:::scale_rows(RoraKO.heatmap[nval,w1:w2])
        row.names(dat_pl)<-unlist(strsplit(input$txtHeatmap,","))[which(unlist(strsplit(input$txtHeatmap,","))%in%erg$SYMBOL)]
      }
    }
    else{
      RoraKO.heatmap<-RoraKO.heatmap[which(RoraKO.heatmap$genes%in%topt$genes),]
      if(input$name_rowsheatman){
        if(mdata$raw_data[[raw_dataset]]$upload$species=="Human" & mdata$raw_data[[raw_dataset]]$upload$gene_type!="SYMBOL"){
          erg<-try(RoraKO.heatmap$genes %>%
                     bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                          OrgDb = org.Hs.eg.db),silent=TRUE)
          w<-sapply(erg[,1],function(z){
            return(which(rownames(RoraKO.heatmap)==z))
          })
          dat_pl<-dat_pl[w,]
          rownames(dat_pl)<-make.unique(erg[,2])
        }
        if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse" & mdata$raw_data[[raw_dataset]]$upload$gene_type!="SYMBOL"){
          erg<-try(RoraKO.heatmap$genes %>%
                     bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                          OrgDb = org.Mm.eg.db),silent=TRUE)
          w<-sapply(erg[,1],function(z){
            return(which(rownames(RoraKO.heatmap)==z))
          })
          dat_pl<-dat_pl[w,]
          rownames(dat_pl)<-make.unique(erg[,2])
        }
      }
    }
    col_r<-c("#000003", "#3e0966", "#af315b", "#fac128", "#fcfea4")
    col_fun <- colorRampPalette(c("darkblue", "white", "red4"))
    col_order<-rep(NA,length(unlist(strsplit(treatment,","))))
    group_order<-rep(NA,length(unlist(strsplit(treatment,","))))
    group<-rep(NA,length(unlist(strsplit(treatment,","))))
    zaehler<-1
    unique_new<-unique(unlist(strsplit(treatment,",")))
    if(input$group_reordering){
      Tab<-actual_group_ordering()
      unique_new<-unique_new[Tab[,3]]
      group<-factor(group,levels=unique_new)
    }
    for(i in 1:length(unique_new)){
      w0<-which(unlist(strsplit(treatment,","))==unique_new[i])
      group[zaehler:(zaehler+length(w0)-1)]<-unique_new[i]
      group_order[c(zaehler:(zaehler+length(w0)-1))]<-w0
      zaehler<-zaehler+length(w0)
    }
    if(input$manuallyheatmapplot){
      Pl<-eval(parse(text=input$ggplotcodeheatmap))
    }
    else{
      Pl<-Heatmap(dat_pl[,group_order],name = "z-score",
                  col = col_fun(100), border = T,column_order=1:length(group_order),
                  row_title_gp = gpar(fontsize = 15, fontface = "bold"),column_split = group,
                  column_title_gp = gpar(fontsize = 15, fontface = "bold"),show_row_names = input$name_rowsheatman,show_column_names = input$name_colsheatman,
                  heatmap_legend_param = list(labels_gp = gpar(fontsize = c(15)),title_gp=gpar(fontsize=15)))
    }
    pl_list<-list()
    pl_list[[1]]<-Pl
    plotdata<-plotdata()
    plotdata[["deg"]][[input$degdataname2]][["Heatmap"]]<-Pl
    plotdata(plotdata)
    heatmap_pl_r(Pl)
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("heatmap.pdf",sep=""))
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("heatmap.jpeg",sep=""),width=input$widthh,height=input$heighth)
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("heatmap.bmp",sep=""),width=input$widthh,height=input$heighth)
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("heatmap.tiff",sep=""),width=input$widthh,height=input$heighth)
        print(Pl)
        dev.off()
      }
      setwd(oldwd)
    }
    output$heatmap_pl <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plothe", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plothe", i)]] <- renderPlot({
        print(pl_list[[i]])
      }, height = input$heighth, width = input$widthh)
    })
    return(Pl)
  })
  ###save plots
  observeEvent(input$actionButtomsaveemapplotgsea,{
    Pl<-enrichmentmapGSEA_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$emapplotgseasavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$emapplotgseasavename,".jpeg",sep=""),width=input$widthgseaenrich,height=input$heightgseaenrich)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$emapplotgseasavename,".bmp",sep=""),width=input$widthgseaenrich,height=input$heightgseaenrich)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$emapplotgseasavename,".tiff",sep=""),width=input$widthgseaenrich,height=input$heightgseaenrich)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsavenetmapplotgsea,{
    Pl<-netmapGSEA_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$Netmapplotgseasavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$Netmapplotgseasavename,".jpeg",sep=""),width=input$widthgseanetmap,height=input$heightgseanetmap)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$Netmapplotgseasavename,".bmp",sep=""),width=input$widthgseanetmap,height=input$heightgseanetmap)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$Netmapplotgseasavename,".tiff",sep=""),width=input$widthgseanetmap,height=input$heightgseanetmap)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsaveridgeplotgsea,{
    Pl<-ridgeplotGSEA_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$ridgeplotgseasavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$ridgeplotgseasavename,".jpeg",sep=""),width=input$widthgsearidge,height=input$heightgsearidge)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$ridgeplotgseasavename,".bmp",sep=""),width=input$widthgsearidge,height=input$heightgsearidge)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$ridgeplotgseasavename,".tiff",sep=""),width=input$widthgsearidge,height=input$heightgsearidge)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsaverunningscoreplotgsea,{
    Pl<-runningscore_plot_gsea_r()
    oldwd<-getwd()
    for(i in 1:length(names_running_score())){
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste(input$runningscoreplotgseasavename,"_",sub(":","_",names_running_score()[i]),".pdf",sep=""))
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste(input$runningscoreplotgseasavename,"_",sub(":","_",names_running_score()[i]),".jpeg",sep=""),width=input$widthgsearunningscore,height=input$heightgsearunningscore)
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste(input$runningscoreplotgseasavename,"_",sub(":","_",names_running_score()[i]),".bmp",sep=""),width=input$widthgsearunningscore,height=input$heightgsearunningscore)
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste(input$upsetplotgseasavename,"_",sub(":","_",names_running_score()[i]),".tiff",sep=""),width=input$widthgsearunningscore,height=input$heightgsearunningscore)
        print(Pl)
        dev.off()
      }
    }
  })
  observeEvent(input$actionButtomsaveupsetplotgsea,{
    Pl<-upsetplotGSEA_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$upsetplotgseasavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$upsetplotgseasavename,".jpeg",sep=""),width=input$widthgseaupset,height=input$heightgseaupset)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$upsetplotgseasavename,".bmp",sep=""),width=input$widthgseaupset,height=input$heightgseaupset)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$upsetplotgseasavename,".tiff",sep=""),width=input$widthgseaupset,height=input$heightgseaupset)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsavebubbleplotgsea,{
    Pl<-BubblePlotGSEA_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$Bubbleplotgseasavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$Bubbleplotgseasavename,".jpeg",sep=""),width=input$widthgseab,height=input$heightgseab)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$Bubbleplotgseasavename,".bmp",sep=""),width=input$widthgseab,height=input$heightgseab)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$Bubbleplotgseasavename,".tiff",sep=""),width=input$widthgseab,height=input$heightgseab)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsavebubbleplot,{
    Pl<-BubblePlot_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$Bubbleplotsavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$Bubbleplotsavename,".jpeg",sep=""),width=input$widthgob,height=input$heightgob)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$Bubbleplotsavename,".bmp",sep=""),width=input$widthgob,height=input$heightgob)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$Bubbleplotsavename,".tiff",sep=""),width=input$widthgob,height=input$heightgob)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsavebarplot,{
    Pl<-barplot_genes()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    for(i in 1:length(barplot_gene_names())){
      if(input$TypePlotSave=="pdf"){
        pdf(paste(input$Barplotsavename,"_",barplot_gene_names()[i],".pdf",sep=""))
        print(Pl[[i]])
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste(input$Barplotsavename,"_",barplot_gene_names()[i],".jpeg",sep=""),width=input$widthb,height=input$heightb)
        print(Pl[[i]])
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste(input$Barplotsavename,"_",barplot_gene_names()[i],".bmp",sep=""),width=input$widthb,height=input$heightb)
        print(Pl[[i]])
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste(input$Barplotsavename,"_",barplot_gene_names()[i],".tiff",sep=""),width=input$widthb,height=input$heightb)
        print(Pl[[i]])
        dev.off()
      }
    }
  })
  observeEvent(input$actionButtomsavevolcano,{
    Pl<-volcano_pl_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$Volcanoplotsavename,".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$Volcanoplotsavename,".jpeg",sep=""),width=input$widthh,height=input$heighth)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$Volcanoplotsavename,".bmp",sep=""),width=input$widthh,height=input$heighth)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$Volcanoplotsavename,".tiff",sep=""),width=input$widthh,height=input$heighth)
      print(Pl)
      dev.off()
    }
  })
  observeEvent(input$actionButtomsaveheatmap,{
    Pl<-heatmap_pl_r()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
    for(j in 1:length(Pl)){
      if(input$TypePlotSave=="pdf"){
        pdf(paste(input$Heatmapplotsavename2,".pdf",sep=""))
        print(Pl[[j]])
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste(input$Heatmapplotsavename2,".jpeg",sep=""),width=input$widthh2,height=input$heighth2)
        print(Pl[[j]])
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste(input$Heatmapplotsavename2,".bmp",sep=""),width=input$widthh2,height=input$heighth2)
        print(Pl[[j]])
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste(input$Heatmapplotsavename2,".tiff",sep=""),width=input$widthh2,height=input$heighth2)
        print(Pl[[j]])
        dev.off()
      }
    }
  })
  
  observeEvent(input$actionButtomsaveheatmap2,{
    Pl<-heatmap_pl_r2()
    oldwd<-getwd()
    if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
      dir.create(paste(input$SavePlotPath,Sys.Date(),"Pathway",sep="/"),recursive = T)
    }
    setwd(paste(input$SavePlotPath,Sys.Date(),"Pathway",sep="/"))
    if(input$TypePlotSave=="pdf"){
      pdf(paste(input$Heatmapplotsavename,"_",gsub(":","_",name_heatmap_2()),".pdf",sep=""))
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="jpeg"){
      jpeg(paste(input$Heatmapplotsavename,"_",gsub(":","_",name_heatmap_2()),".jpeg",sep=""),width=input$widthv,height=input$heightv)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="bmp"){
      bmp(paste(input$Heatmapplotsavename,"_",gsub(":","_",name_heatmap_2()),".bmp",sep=""),width=input$widthv,height=input$heightv)
      print(Pl)
      dev.off()
    }
    if(input$TypePlotSave=="tiff"){
      tiff(paste(input$Heatmapplotsavename,"_",gsub(":","_",name_heatmap_2()),".tiff",sep=""),width=input$widthv,height=input$heightv)
      print(Pl)
      dev.off()
    }
  })
  #reorder groups for heatmap
  
  observeEvent(input$group_reordering_dat_cell_edit, {
    info <- input$group_reordering_dat_cell_edit
    str(info)  # print info to see its structure
    
    modified_data <- info$value
    modified_row <- info$row
    
    # Update the reactiveVal with the modified data
    current_data <- actual_group_ordering()
    current_data[modified_row, "order"] <- modified_data
    actual_group_ordering(current_data)
  })
  observeEvent(input$group_reordering_dat_cell_edit2, {
    info <- input$group_reordering_dat_cell_edit2
    str(info)  # print info to see its structure
    
    modified_data <- info$value
    modified_row <- info$row
    
    # Update the reactiveVal with the modified data
    current_data <- actual_group_ordering()
    current_data[modified_row, "order"] <- modified_data
    actual_group_ordering2(current_data)
  })
  output$group_reordering_dat <- renderDT({
    if(input$group_reordering){
      Tab_out<-DT::datatable(data.frame("group"=unique(unlist(strsplit(input$txtTreatment,","))),"order"=1:length(unique(unlist(strsplit(input$txtTreatment,","))))), editable = TRUE)
    }
    actual_group_ordering(Tab_out$x$data)
    return(Tab_out)
  })
  observeEvent(input$ActionButtomRunDEG,{
    id<-showNotification(paste("Run differential expression analysis...."),closeButton=FALSE)
    metadata<-mdata<-metadata()
    if(length(w<-which(mdata[["deg"]][["complete"]]$name==input$degdataname))>0){
      showModal(modalDialog(
        title = "Error: name already assigned",
        "There is already a deg result with the provided name. Please correct it before proceeding.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      # Exit the function to stop further execution
      return(NULL)
    }
    td<-data.frame("name"=input$degdataname,
                   "normalized dataset"=input$deg_datasetname,
                   "filtering"="no",
                   "original_deg"=NA,
                   "filtering_pvalue"=NA,
                   "filtering_logFC"=NA,
                   "method"=ifelse(mdata$datasets[[input$deg_datasetname]]$parameter$method!="edgeR","DESeq2","edgeR"),
                   "statistical_method"=input$exactorclassic,
                   "contrast"=ifelse(input$exactorclassic=="classical" & mdata$datasets[[input$deg_datasetname]]$parameter$method=="edgeR",input$txtContrast,""))
    raw_dataset<-mdata$datasets[[input$deg_datasetname]]$parameter[["original.dataset"]]
    erg<-FALSE
    if(length(metadata$deg)>0){
      erg<-sapply(1:length(metadata$deg),function(z){
        if(all(is.na(td[1,1:7])==is.na(metadata$deg[[z]][1,1:7]))){
          if(all(td[1,1:7][which(!is.na(td[1,1:7]))]==metadata$deg[[z]][1,1:7][which(!is.na(metadata$deg[[z]][1,1:7]))])){
            return(TRUE)
          }
          else{
            return(FALSE)
          }
        }
        else{
          return(FALSE)
        }
      })
    }
    if(any(erg)){
      showModal(modalDialog(
        title = "Analysis Already Done",
        "The analysis for these parameters has already been performed.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
      return(NULL)
    }
    y<-data_results()[[input$deg_datasetname]]
    Design<-design_results()[[input$deg_datasetname]]
    contrast<-as.numeric(unlist(strsplit(input$txtContrast,",")))
    if(class(y)=="DESeqDataSet"){
      if(!length(which(contrast==1))==1 & length(which(contrast==(-1)))==1 & length(which(contrast==0))==(length(contrast)-2)){
        showModal(modalDialog(
          title = "Wrong contrast assignment",
          "Please assign one group the value '1', one group the value '-1' and the others get value '0'.",
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        removeNotification(id)
        # Exit the function to stop further execution
        return(NULL)
      }
      glmQLFTestfit <- results(y, contrast = c("treatment", levels(y$treatment)[which(contrast==(-1))], levels(y$treatment)[which(contrast==1)]))
      glmQLFTestfit$genes<-rownames(glmQLFTestfit)
    }
    else if(class(y)=="DGEList"){
      if(any(contrast==0)){
        Design<-Design[,contrast!=0]
        Design<-Design[rowSums(Design)>0,]
        y_disp<-estimateDisp(y$counts[,colnames(y$counts)%in%rownames(Design)],design=Design,prior.df=NULL,robust=T)
        y$trended.dispersion<-y_disp$trended.dispersion
        contrast<-contrast[!contrast==0]
      }
      if(input$exactorclassic=="exact"){
        glmQLFTestfit<-exactTest(y)
      }
      else{
        if(mdata$datasets[[input$deg_datasetname]]$parameter$batch.adjusted & length(contrast)>2){
          # Show modal dialog
          showModal(modalDialog(
            title = "Error: DEG for batch adjusted file with more than two groups is not supported by the app at the moment.",
            "Please contact Tim if you want to run this or split up your dataset intwo a two group dataset before.",
            easyClose = TRUE,
            footer = modalButton("Close")
          ))
          
          # Exit the function to stop further execution
          return(NULL)
        }
        glmQLFTestfit<-glmQLFTest(fit <- glmQLFit(y$counts[,colnames(y$counts)%in%rownames(Design)], Design, robust=TRUE,legacy=FALSE,dispersion=y$trended.dispersion),
                                  contrast = contrast)
        #add y$genes$genes as first column for glmQLFTestfit$table
        glmQLFTestfit$genes<-data.frame("genes"=y$genes$genes)
      }
    }
    gq<-glmQLFTestfit_l()
    gq[[input$degdataname]]<-glmQLFTestfit
    glmQLFTestfit_l(gq)
    glmQLFTestfit
    if(class(glmQLFTestfit)=="DESeqResults"){
      tT<-as.data.frame(glmQLFTestfit)
      colnames(tT)<-c("baseMean","logFC","lfcSE","F","PValue","FDR","genes")
      tT$genes<-rownames(tT)
      tT<-tT[,c(7,1:6)]
      tT<-tT[which(!is.na(tT$baseMean)),]
    }
    else{
      tT<-topTags(glmQLFTestfit, n = input$TopTagN) %>%
        data.frame()
    }
    tT<-add_column(tT,gene_symbol=NA,.after=1)   
    tT<-add_column(tT,genename=NA,.after=1)
    tT<-tT[which(!duplicated(tT$genes)),]
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
      d <- try(tT$genes %>%
                 bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL","GENENAME"),
                      OrgDb = org.Mm.eg.db),silent=TRUE)
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
      d <- try(tT$genes %>%
                 bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL","GENENAME"),
                      OrgDb = org.Hs.eg.db),silent=TRUE)
    }
    if(class(d)!="try-error"){
      m_id<-base:::match(tT$genes,d[!duplicated(d[,1]),1])
      tT$gene_symbol[which(!is.na(m_id))]<-d$SYMBOL[!duplicated(d[,1])][na.omit(m_id)]
      tT$genename[which(!is.na(m_id))]<-d$GENENAME[!duplicated(d[,1])][na.omit(m_id)]
    }
    if (all(is.na(tT$gene_symbol))) {
      # Remove the notification
      removeNotification(id)
      
      # Show modal dialog
      showModal(modalDialog(
        title = "Error: Invalid Species or gene variable",
        "No symbol name could be found for your settings. Please check the species provided and/or the gene type (ENSEMBL,SYMBOL or ENTREZID).",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      
      # Exit the function to stop further execution
      return(NULL)
    }
    tTag_all(tT)
    deg<-degdata()
    deg[[input$degdataname]]<-tT
    degdata(deg)
    metadata<-metadata()
    metadata[["deg"]][[input$degdataname]]<-data.frame("normalized dataset"=input$deg_datasetname,
                                                       "filtering"="no",
                                                       "original_deg"=NA,
                                                       "filtering_pvalue"=NA,
                                                       "filtering_logFC"=NA,
                                                       "method"=ifelse(class(glmQLFTestfit)=="DESeqResults","DESeq2","edgeR"),
                                                       "statistical_method"=input$exactorclassic,
                                                       "contrast"=ifelse(input$exactorclassic=="classical" & class(glmQLFTestfit)!="DESeqResults",input$txtContrast,""))
    if(is.null(metadata[["deg"]][["complete"]])){
      metadata[["deg"]][["complete"]]<-data.frame("name"=input$degdataname,
                                                  "normalized dataset"=input$deg_datasetname,
                                                  "filtering"="no",
                                                  "original_deg"=NA,
                                                  "filtering_pvalue"=NA,
                                                  "filtering_logFC"=NA,
                                                  "method"=ifelse(class(glmQLFTestfit)=="DESeqResults","DESeq2","edgeR"),
                                                  "statistical_method"=input$exactorclassic,
                                                  "contrast"=ifelse(input$exactorclassic=="classical" & class(glmQLFTestfit)!="DESeqResults",input$txtContrast,""))
    }
    else{
      if(length(w<-which(metadata[["deg"]][["complete"]]$name==input$degdataname))>0){
        metadata[["deg"]][["complete"]][w,]<-c("name"=input$degdataname,
                                               "normalized dataset"=input$deg_datasetname,
                                               "filtering"="no",
                                               "original_deg"=NA,
                                               "filtering_pvalue"=NA,
                                               "filtering_logFC"=NA,
                                               "method"=ifelse(class(glmQLFTestfit)=="DESeqResults","DESeq2","edgeR"),
                                               "statistical_method"=input$exactorclassic,
                                               "contrast"=ifelse(input$exactorclassic=="classical" & class(glmQLFTestfit)!="DESeqResults",input$txtContrast,""))
      }
      else{
        metadata[["deg"]][["complete"]]<-rbind(metadata[["deg"]][["complete"]],data.frame("name"=input$degdataname,
                                                                                          "normalized dataset"=input$deg_datasetname,
                                                                                          "filtering"="no",
                                                                                          "original_deg"=NA,
                                                                                          "filtering_pvalue"=NA,
                                                                                          "filtering_logFC"=NA,
                                                                                          "method"=ifelse(class(glmQLFTestfit)=="DESeqResults","DESeq2","edgeR"),
                                                                                          "statistical_method"=input$exactorclassic,
                                                                                          "contrast"=ifelse(input$exactorclassic=="classical" & class(glmQLFTestfit)!="DESeqResults",input$txtContrast,"")))
      }
    }
    raw_dataset<-metadata$datasets[[input$deg_datasetname]]$parameter[["original.dataset"]]
    if(!is.null(raw_dataset)){
      if(is.null(metadata[["raw_data"]][[raw_dataset]][["deg"]])){
        metadata[["raw_data"]][[raw_dataset]][["deg"]]<-data.frame("deg_name"=input$degdataname)
      }
      else{
        metadata[["raw_data"]][[raw_dataset]][["deg"]]<-rbind(metadata[["raw_data"]][[raw_dataset]][["deg"]],
                                                                   data.frame("deg_name"=input$degdataname))
        
      }
    }
    metadata(metadata)
    removeNotification(id)
  })
  output$topTagsDEG<-DT::renderDataTable({
    tT<-degdata()[[input$degdataname2]]
    if(length(tT)==0){
      "No DEG calculated yet."
    }
    else{
      if(is.null(metadata()[["deg"]][[input$degdataname2]]$uploaded.dataset)){
      if(input$toptagporfdr=="pvalue"){
        tT<-tT %>%
          data.frame() %>%
          dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(PValue<input$pvaluelogFC)
      }
      if(input$toptagporfdr=="FDR"){
        tT<-tT %>%
          data.frame() %>%
          dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(FDR<input$pvaluelogFC)
      }
      }
      if(!is.null(metadata()[["deg"]][[input$degdataname2]]$uploaded.dataset)){
        tT<-tT %>%
          data.frame() %>%
          dplyr::filter(logFC > log2(input$log2valueTopTag) | logFC < -log2(input$log2valueTopTag)) %>%
          dplyr::filter(PValue<input$pvaluelogFC)
      }
      tT
    }
    tT <- tT[order(abs(tT$logFC), decreasing = TRUE), ]
    tT
  })
  output$TFresults<-DT::renderDataTable({
    result<-TF_results()[[input$chooseTFResult]]
    if("p_ajdust"%in%colnames(result)){
      result<-result[which(result$p_adjust<=input$TF_threshold_pval),]
    }
    else if("p.adj"%in%colnames(result)){
      result<-result[which(result$p.adj<=input$TF_threshold_pval),]
    }
    result
  })
  observeEvent(input$ActionButtonBarplotTF,{
    metadata<-metadata()
    name<-metadata$deg[[input$degdataname3]]$normalized.dataset
    result<-TF_results()[[input$chooseTFResult]]
    if(!all(c("score")%in%colnames(result))){
      showModal(modalDialog(
        title = "Error: the column score and p-value were not found. ",
        paste("Please choose another TF result.",sep=""),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
  n_tfs<-input$numbertfBarplot
  if(input$TF_userspecifiedBarplot){
    tf<-unlist(strsplit(input$tfbarplot,","))
    n_tfs<-length(unlist(strsplit(input$tfbarplot,",")))
    result<-result[which(result$source%in%tf),]
  }
  msk <- result$score > 0
  result[msk, 'rnk'] <- rank(-result[msk, 'score'])
  result[!msk, 'rnk'] <- rank(-abs(result[!msk, 'score']))
  tfs <- result %>%
    arrange(rnk) %>%
    head(n_tfs) %>%
    pull(source)
  result <- result %>%
    filter(source %in% tfs)
  # Plot
  Pl<-ggplot(result, aes(x = reorder(source, score), y = score)) + 
    geom_bar(aes(fill = score), stat = "identity") +
    scale_fill_gradient2(low = "darkblue", high = "red4", 
                         mid = "whitesmoke", midpoint = 0) + 
    theme_minimal() +
    theme(axis.title = element_text(face = "bold", size = 12),
          axis.text.x = 
            element_text(angle = 45, hjust = 1, size =10, face= "bold"),
          axis.text.y = element_text(size =10, face= "bold"),
          panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank()) +
    xlab("TFs")
  
  pl_list<-list(Pl)
  output$plotbarplottf <- renderUI({
    tagList(
      lapply(seq_along(pl_list), function(i) {
        plotOutput(paste0("plotbarplottf", i),height = "100%", width = "100%")
      })
    )
  })
  lapply(seq_along(pl_list), function(i) {
    output[[paste0("plotbarplottf", i)]] <- renderPlot({
      print(pl_list[[i]])
    }, height = input$heightbarplottf, width = input$widthbarplottf)
  })
  pd<-plotdata()
  pd[["TF"]][[input$chooseTFResult]][["Barplot"]]<-Pl
  plotdata(pd)
  })
  observeEvent(input$ActionButtonVolcanoTF,{
    metadata<-metadata()
    name<-metadata$deg[[input$degdataname3]]$normalized.dataset
    result<-TF_results()[[input$chooseTFResult]]
    if(any(colnames(result)=="p.adj")){
      w<-which(colnames(result)=="p.adj")
      colnames(result)[w]<-"p_adjust"
    }
    if(!all(c("score","p_adjust")%in%colnames(result))){
      showModal(modalDialog(
        title = "Error: the column score and p-value were not found. ",
        paste("Please choose another TF result.",sep=""),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    result$DAT<-ifelse(result$score<0 & result$p_adjust<0.05,"Down",
                       ifelse(result$score>0 & result$p_adjust<0.05,"Up","Non-DA"))
    pl<-ggplot2::ggplot(result, aes(x=score, y=p_adjust, label=source))+
      geom_point(aes(color=DAT), 
                 alpha=0.5, 
                 size=2.5, 
                 shape=20) + 
      theme_bw()+
      scale_color_manual(values =c("black","red4", "darkblue")) +
      labs(x="activation score",
           y="-log10 [FDR-value]",
           title="Volcano-Plot") +

      theme(plot.title = element_text(hjust = 0.5, size = 24),
            legend.position = "right",
            panel.grid=element_blank(), 
            legend.title=element_text(size=16,face="bold"),
            legend.text= element_text(size=16,face="bold"),
            axis.title = element_text(size = 18,face="bold"), 
            axis.text = element_text(size = 16,face="bold"))
  })
  observeEvent(input$ActionButtonHeatmapTF,{
    metadata<-metadata()
    name<-metadata$deg[[input$degdataname3]]$normalized.dataset
    result<-TF_results()[[input$chooseTFResult]]
    
    if(!any(c("p_adjust","p.adj")%in%colnames(result))){
      showModal(modalDialog(
        title = "Error: Wrong TF result.",
        paste("Please choose one of the non sample specific result tables."),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    w<-which(sapply(metadata$TF$complete$name,function(z){
      grepl(z,input$chooseTFResult)
    }))
    result_val<-TF_results()[[paste0(metadata$TF$complete$name[w],"_sample_tab")]]
    treat<-metadata$datasets[[name]]$treatment_definition
    names(treat)<-unique(result_val$condition)
    
    # Transform result_val into a matrix
    heatmap_data <- dcast(result_val, source ~ condition, value.var = "score")
    
    # Set row names as TF names and remove the first column
    rownames(heatmap_data) <- heatmap_data$source
    heatmap_data <- as.matrix(heatmap_data[, -1])
    significant_TFs <- result$source[result$p_adjust < input$TF_threshold_pval]
    heatmap_data <- heatmap_data[order(result$p_adjust), ]
    # Subset heatmap data to include only significant TFs
    if(input$allTF){
      heatmap_data <- heatmap_data[rownames(heatmap_data) %in% significant_TFs, ]
    }
    else if(!input$allTF & !input$TF_userspecify){
      if(nrow(heatmap_data)<1){
        showModal(modalDialog(
          title = "Error: No TF found",
          paste("After filtering there is no TF satisfying the p-value threshold: ",input$TF_threshold_pval,sep=""),
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        return(NULL)
      }
      heatmap_data<-heatmap_data[1:input$TF_number_heatmap,]
    }
    else if(!input$allTF & input$TF_userspecify){
      if(any(unlist(strsplit(input$TF_userspecified,","))%in%rownames(heatmap_data))){
        heatmap_data<-heatmap_data[which(rownames(heatmap_data)%in%unlist(strsplit(input$TF_userspecified,","))),]
      }
      else{
        showModal(modalDialog(
          title = "Error: No TF found",
          paste("No transcription factor fitted to the user defined names: ",paste(unlist(strsplit(input$TF_userspecified,",")),collapse=","),sep=""),
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        return(NULL)
      }
    }
    if(nrow(heatmap_data)<1){
      showModal(modalDialog(
        title = "Error: No TF found",
        paste("After filtering there is no TF satisfying the p-value threshold: ",input$TF_threshold_pval,sep=""),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    heatmap_data <- t(scale(t(heatmap_data)))
    col_fun <- colorRampPalette(c("darkblue", "white", "red4"))
    Pl<-Heatmap(heatmap_data,name = "TF Activity",
                col = col_fun(100), border = T,column_order=1:length(treat),
                row_title_gp = gpar(fontsize = 15, fontface = "bold"),column_split = treat,
                column_title_gp = gpar(fontsize = 15, fontface = "bold"),show_row_names = input$name_rowsheatmantf,show_column_names = input$name_colsheatmantf,
                heatmap_legend_param = list(labels_gp = gpar(fontsize = c(15)),title_gp=gpar(fontsize=15,fontface="bold")))
    pl_list<-list(Pl)
    output$plotheatmaptf <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotheatmaptf", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotheatmaptf", i)]] <- renderPlot({
        print(pl_list[[i]])
      }, height = input$heighthtf, width = input$widthhtf)
    })
    pd<-plotdata()
    pd[["TF"]][[input$chooseTFResult]][["Heatmap"]]<-Pl
    plotdata(pd)
  })
  output$TobTagsContrast <- renderTable({
    if(metadata()[["datasets"]][[input$deg_datasetname]][["parameter"]][["method"]]=="DESeq2"){
      daten_out<-as.data.frame(matrix(NA,nrow=length(levels(data_results()[[input$deg_datasetname]]$treatment)),2))
      daten_out[,1]<-levels(data_results()[[input$deg_datasetname]]$treatment)
      daten_out[,2]<-unlist(strsplit(input$txtContrast,","))
      colnames(daten_out)<-c("observation","treatment")
    }
    else{
      daten_out<-as.data.frame(matrix(NA,nrow=length(colnames(design_results()[[input$deg_datasetname]])),2))
      daten_out[,1]<-colnames(design_results()[[input$deg_datasetname]])
      daten_out[,2]<-unlist(strsplit(input$txtContrast,","))
      colnames(daten_out)<-c("observation","treatment")
    }
    return(daten_out)
  })
  output$plotBCV<-renderPlot({
    plotBCV(data_results()[[input$histnormdata]])
  })
  plotqldisp_r<-reactive({
    norm_data<-metadata()$deg[[input$degdataname2]][["normalized.dataset"]]
    y<-data_results()[[norm_data]]
    Design<-design_results()[[norm_data]]
    contrast<-as.numeric(unlist(strsplit(metadata()$deg[[input$degdataname2]]$contrast,",")))
    if(any(contrast==0)){
      Design<-Design[,contrast!=0]
      Design<-Design[rowSums(Design)>0,]
      y_disp<-estimateDisp(y$counts[,colnames(y$counts)%in%rownames(Design)],design=Design,prior.df=NULL,robust=T)
      y$trended.dispersion<-y_disp$trended.dispersion
      contrast<-contrast[!contrast==0]
    }
    fit <-glmQLFit(y$counts[,colnames(y$counts)%in%rownames(Design)], Design, robust=TRUE,legacy=FALSE,dispersion=y$trended.dispersion)
    plotQLDisp(fit)
  })
  output$plotQLDisp<-renderPlot({
    plotqldisp_r()
  })
  observeEvent(input$heatmapssgsea,{
    dat_set<-as.data.frame(topTable(ssgsea_results()[[input$selectssgsea]], coef=2, n=Inf))
    colnames(dat_set)[colnames(dat_set)=="adj.P.Val"]<-"FDR"
    dat_set$signif<-ifelse(dat_set$FDR<input$pvaluelogFCssgsea & dat_set$logFC<0,"Down",
                           ifelse(dat_set$FDR<input$pvaluelogFCssgsea&dat_set$logFC>0,"Up","Non-DE"))
    dat_set$signif <- factor(dat_set$signif, levels = c("Non-DE","Up", "Down"))
    dat_set$Label<-rownames(dat_set)
    dat_set<- dat_set[order(abs(dat_set$logFC), decreasing = TRUE), ]
    n_genes<-ifelse(input$ShowAllGenesHeatssgsea,1000000,input$TopTagNHssgsea)
    dat_set<-dat_set[which(dat_set$FDR<input$p_value_ssgsea),][1:min(length(which(dat_set$FDR<input$p_value_ssgsea)),n_genes),]
    mdata<-metadata()
    norm_dataset<-mdata$ssgsea$complete$normalized_data[which(mdata$ssgsea$complete$name==input$selectssgsea)]
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    w1<-which(colnames(raw_data()[[raw_dataset]])==mdata$raw_data[[raw_dataset]]$upload$first_sample_column)
    w2<-which(colnames(raw_data()[[raw_dataset]])==mdata$raw_data[[raw_dataset]]$upload$last_sample_column)
    dat_set_names<-colnames(raw_data()[[raw_dataset]])[w1:w2]
    treatment<-mdata$raw_data[[raw_dataset]]$upload$treatment
    n_genes<-ifelse(input$ShowAllGenesHeatssgsea,1000000,input$TopTagNHssgsea)
    RoraKO.heatmap <- ssgsea()[[input$selectssgsea]]
    w<-which(colnames(RoraKO.heatmap)%in%dat_set_names)
    dat_pl<-pheatmap:::scale_rows(RoraKO.heatmap[,w])
    cn<-colnames(dat_pl)
    rn<-rownames(dat_pl)[which(rownames(dat_pl)%in%rownames(dat_set))]
    col_r<-c("#000003", "#3e0966", "#af315b", "#fac128", "#fcfea4")
    col_fun <- colorRampPalette(c("darkblue", "white", "red4"))
    col_order<-rep(NA,length(unlist(strsplit(treatment,","))))
    group_order<-rep(NA,length(unlist(strsplit(treatment,","))))
    group<-rep(NA,length(unlist(strsplit(treatment,","))))
    zaehler<-1
    unique_new<-unique(unlist(strsplit(treatment,",")))
    for(i in 1:length(unique_new)){
      w0<-which(unlist(strsplit(treatment,","))==unique_new[i])
      group[zaehler:(zaehler+length(w0)-1)]<-unique_new[i]
      group_order[c(zaehler:(zaehler+length(w0)-1))]<-w0
      zaehler<-zaehler+length(w0)
    }
    if(length(which(rownames(dat_pl)%in%rownames(dat_set)))==1){
      dat_pl<-matrix(dat_pl[which(rownames(dat_pl)%in%rownames(dat_set)),group_order],nrow=1)
      colnames(dat_pl)<-cn
      row.names(dat_pl)<-rn
    }
    else{
      dat_pl<-dat_pl[which(rownames(dat_pl)%in%rownames(dat_set)),group_order]
    }
    Pl<-Heatmap(dat_pl,name = "z-score",
                col = col_fun(100), border = T,column_order=1:length(group_order),
                row_title_gp = gpar(fontsize = 15, fontface = "bold"),column_split = group,
                column_title_gp = gpar(fontsize = 15, fontface = "bold"),show_row_names = input$name_rowsheatmanssgsea,show_column_names = input$name_colsheatmanssgsea,
                heatmap_legend_param = list(labels_gp = gpar(fontsize = c(15)),title_gp=gpar(fontsize=15)))
    pl_list<-list()
    pl_list[[1]]<-Pl
    plotdata<-plotdata()
    plotdata[["ssgsea"]][[input$selectssgsea]][["Heatmap"]]<-Pl
    plotdata(plotdata)
    heatmap_pl_r(Pl)
    'if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("heatmap.pdf",sep=""))
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("heatmap.jpeg",sep=""),width=input$widthh,height=input$heighth)
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("heatmap.bmp",sep=""),width=input$widthh,height=input$heighth)
        print(Pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("heatmap.tiff",sep=""),width=input$widthh,height=input$heighth)
        print(Pl)
        dev.off()
      }
      setwd(oldwd)
    }'
    output$heatmapplssgsea <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plothessgsea", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plothessgsea", i)]] <- renderPlot({
        print(pl_list[[i]])
      }, height = input$heighthssgsea, width = input$widthhssgsea)
    })
    return(Pl)
  })
  observeEvent(input$ssgsea_volcano,{
    dat_set<-as.data.frame(topTable(ssgsea_results()[[input$selectssgsea]], coef=2, n=Inf))
    colnames(dat_set)[colnames(dat_set)=="adj.P.Val"]<-"FDR"
    dat_set$signif<-ifelse(dat_set$FDR<input$pvaluelogFCssgsea & dat_set$logFC<0,"Down",
                           ifelse(dat_set$FDR<input$pvaluelogFCssgsea&dat_set$logFC>0,"Up","Non-DE"))
    dat_set$signif <- factor(dat_set$signif, levels = c("Non-DE","Up", "Down"))
    dat_set$Label<-rownames(dat_set)
    pl<-ggplot2::ggplot(dat_set, aes(x=logFC, y=-log10(FDR), label=Label))+
      geom_point(aes(color=signif), 
                 alpha=0.5, 
                 size=2.5, 
                 shape=20) + 
      theme_bw()+
      scale_color_manual(values =c("black","red4", "darkblue")) +
      labs(x="log2 [fold change]",
           y="-log10 [FDR-value]",
           title="Volcano-Plot") +
      geom_hline(yintercept = -log10(input$pvaluelogFCssgsea), 
                 lty=4,col="black",
                 lwd=0.75)+
      theme(plot.title = element_text(hjust = 0.5, size = 24),
            legend.position = "right",
            panel.grid=element_blank(), 
            legend.title=element_text(size=16,face="bold"),
            legend.text= element_text(size=16,face="bold"),
            axis.title = element_text(size = 18,face="bold"), 
            axis.text = element_text(size = 16,face="bold"))
    if(input$textlabelvolcanossgsea){
      geom_text_repel(col="blue", box.padding = 0.5,max.overlaps = Inf)
    }
  pl_list<-list()
  pl_list[[1]]<-pl
  plotdata<-plotdata()
  plotdata[["ssgsea"]][[input$selectssgsea]][["Volcano"]]<-pl
  plotdata(plotdata)
  output$volcano_pl_ssgsea <- renderUI({
    tagList(
      lapply(seq_along(pl_list), function(i) {
        plotOutput(paste0("plotvossgsea", i),height = "100%", width = "100%")
      })
    )
  })
  lapply(seq_along(pl_list), function(i) {
    output[[paste0("plotvossgsea", i)]] <- renderPlot({
      print(pl_list[[i]])
    }, height = input$heightvssgsea, width = input$widthvssgsea)
  })
  })
  observeEvent(input$actionButtom3,{
    id<-showNotification(paste("Run pathway enrichment analysis"),duration=NULL,closeButton=FALSE)
    mdata<-metadata()
    norm_dataset<-mdata$deg[[input$degresults]]$normalized.dataset
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    metadata<-metadata()
    erg<-FALSE
    if(any(names(or_results())==input$nameorresults)){
      showModal(modalDialog(
        title = "Error: name already assigned",
        "There is already a overrepresentation result with the provided name. Please correct it before proceeding.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      # Exit the function to stop further execution
      return(NULL)
    }
    if(length(which(metadata$OR$complete$deg_analysis==input$degresults))>0){
      td<-data.frame("name"=input$nameorresults,"database"=input$EnrichmentMethod,"deg_analysis"=input$degresults)
      erg<-sapply(which(metadata$OR$complete$deg_analysis==input$degresults),function(z){
        if(all(is.na(td[1,2:3])==is.na(metadata$OR$complete[z,2:3]))){
          if(all(na.omit(td[1,2:3])==na.omit(metadata$OR$complete[z,2:3]))){
            return(TRUE)
          }
          else{
            return(FALSE)
          }
        }
        else{
          return(FALSE)
        }
      })
    }
    if(any(erg)){
      showModal(modalDialog(
        title = "Analysis Already Done",
        "The analysis for these parameters has already been performed.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
    }
    else if(metadata()[["deg"]][[input$degresults]]$filtering=="no"){
      showModal(modalDialog(
        title = "No filtering applied",
        "Please filter deg results, before running GO.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
    }
    else{
    if(input$degresults%in%names(degdata())){
      toptags<-degdata()[[input$degresults]]
    }
    toptags$genes<-str_split_i(toptags$genes, "\\.", 1)
    if(!is.null(metadata()[["deg"]][[input$degresults]]$uploaded.dataset)){
      if(metadata()[["deg"]][[input$degresults]]$uploaded.dataset){
      }
    }
    if(is.null(metadata()[["deg"]][[input$degresults]]$uploaded.dataset)){
      prev_res<-data_results()[[metadata()[["deg"]][[input$degresults]][["normalized.dataset"]]]]
      if(class(prev_res)=="DGEList"){
        y<-prev_res$genes$genes
      }
      else{
        y<-rownames(prev_res)
      }
    }
    else{
      y<-degdata()[[metadata()[["deg"]][[input$degresults]]$original_deg]]$genes
    }
    if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        d <- toptags$genes %>%
          bitr(.,fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Mm.eg.db)
        bg <- y %>%
          bitr(.,fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Mm.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        d <- toptags$genes %>%
          bitr(.,fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Hs.eg.db)
        bg <- y %>%
          bitr(.,fromType = "ENSEMBL", toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Hs.eg.db)
      }
    }
    if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENTREZID"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        d <- toptags$genes %>%
          bitr(.,fromType = "ENTREZID", toType = c("ENSEMBL", "SYMBOL"),
               OrgDb = org.Mm.eg.db)
        bg <- y %>%
          bitr(.,fromType = "ENTREZID", toType = c("ENSEMBL", "SYMBOL"),
               OrgDb = org.Mm.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        d <- toptags$genes %>%
          bitr(.,fromType = "ENTREZID", toType = c("ENSEMBL", "SYMBOL"),
               OrgDb = org.Hs.eg.db)
        bg <- y %>%
          bitr(.,fromType = "ENTREZID", toType = c("ENSEMBL", "SYMBOL"),
               OrgDb = org.Hs.eg.db)
      }
    }
    if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="SYMBOL"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        d <- toptags$genes %>%
          bitr(.,fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"),
               OrgDb = org.Mm.eg.db)
        bg <- y %>%
          bitr(.,fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"),
               OrgDb = org.Mm.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        d <- toptags$genes %>%
          bitr(.,fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"),
               OrgDb = org.Hs.eg.db)
        bg <- y %>%
          bitr(.,fromType = "SYMBOL", toType = c("ENSEMBL", "ENTREZID"),
               OrgDb = org.Hs.eg.db)
      }
    }
    if(input$EnrichmentMethod=="GO"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        AdJun.RoraKO_ego <- enrichGO(gene   = d$ENSEMBL,
                                     universe      =bg$ENSEMBL,
                                     keyType       = "ENSEMBL",
                                     OrgDb         = org.Mm.eg.db,
                                     ont           = "ALL",
                                     pAdjustMethod = "BH",
                                     pvalueCutoff  = 1,
                                     qvalueCutoff  = 1,
                                     readable      = TRUE)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        AdJun.RoraKO_ego <- enrichGO(gene   = d$ENSEMBL,
                                     universe      =bg$ENSEMBL,
                                     keyType       = "ENSEMBL",
                                     OrgDb         = org.Hs.eg.db,
                                     ont           = "ALL",
                                     pAdjustMethod = "BH",
                                     pvalueCutoff  = 1,
                                     qvalueCutoff  = 1,
                                     readable      = TRUE)
      }
    }
    if(input$EnrichmentMethod=="kegg"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        AdJun.RoraKO_ego <- enrichKEGG(gene   = d$ENTREZID,
                                       universe      = bg$ENTREZID,
                                       keyType       = "kegg",
                                       organism      = "mmu",
                                       pAdjustMethod = "BH",
                                       pvalueCutoff  = 1,
                                       qvalueCutoff  = 1
        )
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        AdJun.RoraKO_ego <- enrichKEGG(gene   = d$ENTREZID,
                                       universe      = bg$ENTREZID,
                                       keyType       = "kegg",
                                       organism      = "hsa",
                                       pAdjustMethod = "BH",
                                       pvalueCutoff  = 1,
                                       qvalueCutoff  = 1
        )
      }
    }
    if(input$EnrichmentMethod=="wiki"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        AdJun.RoraKO_ego <- enrichWP(gene   = d$ENTREZID,
                                     organism      = "Mus musculus")
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        AdJun.RoraKO_ego <- enrichWP(gene   = d$ENTREZID,
                                     organism      = "Homo sapiens")
      }
    }
    if(input$EnrichmentMethod=="reactome"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        AdJun.RoraKO_ego <- ReactomePA::enrichPathway(gene   = d$ENTREZID,
                                                      organism      = "mouse")
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        AdJun.RoraKO_ego <- enrichPathway(gene   = d$ENTREZID,
                                          organism      = "human")
      }
    }
    orr<-or_results()
    orr[[input$nameorresults]]<-AdJun.RoraKO_ego
    or_results(orr)
    metadata<-metadata()
    metadata[["OR"]][[input$nameorresults]]<-data.frame("database"=input$EnrichmentMethod,"deg_analysis"=input$degresults)
    if(is.null(metadata[["OR"]][["complete"]])){
      metadata[["OR"]][["complete"]]<-data.frame("name"=input$nameorresults,"database"=input$EnrichmentMethod,"deg_analysis"=input$degresults)
    }
    else{
      if(length(w<-which(metadata[["OR"]][["complete"]]$name==input$nameorresults))==0){
        metadata[["OR"]][["complete"]]<-rbind(metadata[["OR"]][["complete"]],data.frame("name"=input$nameorresults,"database"=input$EnrichmentMethod,"deg_analysis"=input$degresults))
      }
      else{
        metadata[["OR"]][["complete"]][w,]<-data.frame("name"=input$nameorresults,"database"=input$EnrichmentMethod,"deg_analysis"=input$degresults)
      }
    }
    norm_dataset<-metadata$deg[[input$degresults]]$normalized.dataset
    raw_dataset<-metadata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    if(is.null(metadata[["raw_data"]][[raw_dataset]][["or"]])){
      metadata[["raw_data"]][[raw_dataset]][["or"]]<-data.frame("or_name"=input$nameorresults)
    }
    else{
      metadata[["raw_data"]][[raw_dataset]][["or"]]<-rbind(metadata[["raw_data"]][[raw_dataset]][["or"]],
                                                                 data.frame("or_name"=input$nameorresults))
      
    }
    metadata(metadata)
    EnrichmentAnalysis_r(AdJun.RoraKO_ego)
    removeNotification(id)
    }
  })
  output$data_table <- renderDT({
    datset<-metadata()[["OR"]][["complete"]]
    if(is.null(datset)){
      datset<-"No OR calculated yet"
    }
    datatable(datset, options = list(pageLength = 5, autoWidth = TRUE))
  })
  output$data_table_gsea <- renderDT({
    datset<-metadata()[["GSEA"]][["complete"]]
    if(is.null(datset)){
      datset<-"No GSEA calculated yet"
    }
    datatable(datset, options = list(pageLength = 5, autoWidth = TRUE))
  })
  output$data_table_dataset <- renderDT({
    datset<-metadata()[["dataset"]][["complete"]]
    if(is.null(datset)){
      datset<-"No normalisation calculated yet"
    }
    datatable(datset, options = list(pageLength = 5, autoWidth = TRUE))
  })
  output$data_table_goat <- renderDT({
    datset<-metadata()[["GOAT"]][["complete"]]
    if(is.null(datset)){
      datset<-"No GOAT calculated yet"
    }
    datatable(datset, options = list(pageLength = 5, autoWidth = TRUE))
  })
  output$data_table_deg <- renderDT({
    datset<-metadata()[["deg"]][["complete"]]
    if(is.null(datset)){
      datset<-"No DEG calculated yet"
    }
    datatable(datset, options = list(pageLength = 5, autoWidth = TRUE))
  })
  output$data_table_gsea <- renderDT({
    datset<-metadata()[["GSEA"]][["complete"]]
    if(is.null(datset)){
      datset<-"No GSEA calculated yet"
    }
    datatable(datset, options = list(pageLength = 5, autoWidth = TRUE))
  })
  output$GSEA_analysis<-DT::renderDataTable({
    dat_set<-as.data.frame(gsea_results()[[input$selectgsea]]@result)
    dat_set<-dat_set[order(dat_set$rank),]
    return(dat_set)
  })
  output$GOAT_analysis<-DT::renderDataTable({
    dat_set<-as.data.frame(goat_results()[[input$selectgoat]])
    rm_column<-c("parent_id","genes","genes_signif")
    return(dat_set[,-c(which(colnames(dat_set)%in%rm_column))])
  })
  output$ssgsea_analysis<-DT::renderDataTable({
    dat_set<-as.data.frame(topTable(ssgsea_results()[[input$selectssgsea]], coef=2, n=Inf))
    return(dat_set)
  })
  
  GSEA_analysis_download<-reactive({
    dat_set<-as.data.frame(gsea_results()[[input$selectgsea]]@result)
    dat_set<-dat_set[order(dat_set$rank),]
    return(dat_set)
  })
  PathwayEnrich_analysis_down<-reactive({
    dat_set<-as.data.frame(gsea_results()[[input$selectgsea]]@result)
    dat_set<-dat_set[order(dat_set$rank),]
    return(dat_set)
  })
  PathwayEnrich_analysis_down_goat<-reactive({
    dat_set<-as.data.frame(goat_results()[[input$selectgoat]])
    return(dat_set)
  })
  observeEvent(input$copyvisse, {
    write_clip(L[,c("")],object_type = "table")
  })
  observeEvent(input$openvissecloud, {
    browseURL("https://www.visse.cloud/input/gsea")
  })
  observeEvent(input$runvissecomputeMsigOverlap, {
    msigdb_hs = getMsigdb()
    msigdb_hs_sub = subsetCollection(msigdb_hs, c('c5'))
    rm(msigdb_hs)
    name_msig<-sapply(msigdb_hs_sub,setName)
    name_msig_sub<-name_msig[which(substring(name_msig,1,2)=="GO")]
    cor_name_msig_sub<-tolower(gsub("_", " ", substring(name_msig_sub,6,nchar(name_msig_sub))))
    if(input$vissechooseGSEA%in%names(gsea_results())){
      result<-gsea_results()[[input$vissechooseGSEA]]
    }
    else if(input$vissechooseGSEA%in%names(goat_results())){
        result<-goat_results()[[input$vissechooseGSEA]]
        if(input$vissefilterresults){
          result<-result[which(result[,input$vissefiltercolumn]<input$vissefiltercutoff),]
        }
        m_id<-match(tolower(result$name),cor_name_msig_sub)
        result<-result[which(!is.na(m_id)),]
        result$name_cor<-name_msig_sub[na.omit(m_id)]
      }
        geneset_act = msigdb_hs_sub[name_msig_sub[na.omit(m_id)]]
        name_msig<-sapply(geneset_act,setName)
        gs_ovlap = computeMsigOverlap(geneset_act, thresh = input$visse_thresh,measure=input$visse_measure)
        #create an overlap network
        gs_ovnet = computeMsigNetwork(gs_ovlap, geneset_act)
        #plot the network
        set.seed(1902) #set seed for reproducible layout
        pl<-plotMsigNetwork(gs_ovnet,rmUnmarkedGroups = TRUE)
        geneset_stats<-result[[input$visseeffectsize]]
        names(geneset_stats)<-result$name_cor
        pl_stat<-plotMsigNetwork(gs_ovnet, genesetStat = geneset_stats,rmUnmarkedGroups = TRUE)
        grps = findMsigClusters(gs_ovnet,
                                genesetStat = geneset_stats,
                                alg = cluster_walktrap,
                                minSize = 5)
        pl_stat_grp<-plotMsigNetwork(gs_ovnet, markGroups = grps, genesetStat = geneset_stats)
        pl_sub_graph<-plotMsigNetwork(
          gs_ovnet,
          maxGrp = 12,
          markGroups = grps,
          genesetStat = geneset_stats,
          rmUnmarkedGroups = F
        )
        pl_Word_cl_name<-plotMsigWordcloud(msigdb_hs_sub,grps, type = 'Name')
        pl_Word_cl_short<-plotMsigWordcloud(msigdb_hs_sub,grps, type = 'Short')
        genestat_tab<-degdata()[[metadata()[["GOAT"]][["complete"]][which(metadata()[["GOAT"]][["complete"]]$name==input$vissechooseGSEA),"deg_analysis"]]]
        genestats<-genestat_tab$logFC
        if(is.null(genestat_tab$gene_symbol)){
          names(genestats)<-genestat_tab$genes
        }
        else{
          names(genestats)<-genestat_tab$gene_symbol
        }
        rm(genestat_tab)
        pl_genestat<-plotGeneStats(genestats, msigdb_hs_sub, grps) +
          geom_hline(yintercept = 0, colour = 2, lty = 2)
        
        #load PPI from the msigdb package
        ppi = getIMEX('hs', inferred = TRUE)
        #create the PPI plot
        set.seed(1902)
        pl_protein<-plotMsigPPI(
          ppi,
          msigdb_hs_sub,
          grps,
          geneStat = genestats,
          threshStatistic = 0.4,
          threshConfidence = 0.01,
          topN=5
        )
        cluster_pathway<-data.frame("pathway"=unlist(grps))
        cluster_pathway$cluster<-rep(1:length(grps),sapply(grps,function(z)length(z)))

        visse_result<-list("plots"=list("genestat"=pl_genestat,"word_cl_short"=pl_Word_cl_short,
                      "word_cl_name"=pl_Word_cl_name,"sub_graph"=pl_sub_graph,
                      "protein"=pl_protein),
                      "data"=list("genestats"=genestats,"msigdb_sub"=msigdb_hs_sub,
                                  "grps"=grps,"gs_ovnet"=gs_ovnet,
                                  "geneset_stats"=geneset_stats,
                                  "result"=result,
                                  "cluster_pathway"=cluster_pathway),
                      "metadata"=(metadata<-data.frame("seed"=1902,"gsea"=input$vissechooseGSEA,
                                                       "effectsize"=input$visseeffectsize,
                                                       "filter_true_false"=input$vissefilterresults,
                                                       "filter_column"=input$vissefiltercolumn,
                                                       "filter_cut_off"=input$vissefiltercutoff,
                                                       "cluster_nr"=length(grps),
                                                       "gsea_anaylsis"=input$vissechooseGSEA,
                                                       "ts"=format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "America/New_York")
                                                       )
                      )
        )
        vr<-visse_results()
        vr[[input$namevisseoutput]]<-visse_result
        visse_results(vr)
  }
  )
  observeEvent(input$gsea_degname, {
    req(input$gsea_degname)  # Ensure input is available
    
    # Update the reactive values based on the selected input
    GSEA_analysis_r(gsea_results()[[input$gsea_degname]])
    GSEA_analysis_r2(gsea_results()[[input$gsea_degname]])
  })
  observeEvent(input$actionButtomGOAT,{
    id<-showNotification(paste("Run GOAT analysis"),duration=NULL,closeButton=FALSE)
    mdata<-metadata()
    if(length(w<-which(mdata[["GOAT"]][["complete"]]$name==input$nameGOATresults))>0){
      showModal(modalDialog(
        title = "Error: name already assigned",
        "There is already a GOAT result with the provided name. Please correct it before proceeding.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      # Exit the function to stop further execution
      return(NULL)
    }
    norm_dataset<-mdata$deg[[input$GOAT_degname]]$normalized.dataset
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    metadata<-metadata()
    erg<-FALSE
    if(length(which(metadata$GOAT$complete$deg_analysis==input$GOAT_degname))>0){
      td<-data.frame("name"=input$nameGOATresults,"database"=input$GOATDatabase,"deg_analysis"=input$GOAT_degname,"minGSSize" = input$minGSSizeGOAT,"maxGSSize" = input$maxGSSizeGOAT)
      erg<-sapply(which(metadata$GOAT$complete$deg_analysis==input$GOAT_degname),function(z){
        if(all(is.na(td[1,2:5])==is.na(metadata$GOAT$complete[z,2:5]))){
          if(all(na.omit(td[1,2:5])==na.omit(metadata$GOAT$complete[z,2:5]))){
            return(TRUE)
          }
          else{
            return(FALSE)
          }
        }
        else{
          FALSE
        }
      })
    }
    if(any(erg)){
      showModal(modalDialog(
        title = "Analysis Already Done",
        "The analysis for these parameters has already been performed.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
      return(NULL)
    }
    else{
    ttag<-degdata()[[input$GOAT_degname]]%>%
      data.frame()
    ttag$genes<-str_split_i(ttag$genes, "\\.", 1)
    colnames(ttag)[1]<-"gene_id"
    w_rm<-which(as.data.frame(table(ttag$gene_id))$Freq>1)
    w_rm_fin<-NULL
    if(length(w_rm)>0 & !is.null(ttag$logCPM)){
      for(i in 1:length(w_rm)){
        w_nam<-as.data.frame(table(ttag$gene_id))[w_rm[i],1]
        w_nam_dat<-which(ttag$gene_id==w_nam)
        w_nam_dat_fin<-which(ttag$logCPM[w_nam_dat]==max(ttag$logCPM[w_nam_dat]))
        w_rm_fin<-c(w_rm_fin,w_nam_dat[-w_nam_dat_fin])
      }
      ttag<-ttag[-w_rm_fin,]
    }
    else if(length(w_rm)>0){
      ttag<-ttag[!duplicated(ttag$gene_id),]
    }
    genelist <- ttag[sort.int(ttag$logFC,decreasing =T,index.return = T)$ix,]
    genelist$signif<-genelist$PValue<0.05
    genelist$effectsize<-genelist$logFC
    if(input$GOATDatabase%in%c("Hallmark","KEGG","Reactome","Wiki","bader","GO")){
      try(setwd(input$reloadpathgoat),silent=T)
      if(getwd()!=input$reloadpathgoat){
        showModal(modalDialog(
          title = "Filepath not correct.",
          "The provided file path could not be found.",
          easyClose = FALSE,
          footer = modalButton("OK")
        ))
        removeNotification(id)
        return(NULL)
      }
      else{
        if(input$GOATDatabase=="KEGG"){
          erg<-"c2.cp.reactome.v2024.1.Hs.entrez.gmt"%in%list.files()
        }
        if(input$GOATDatabase=="Reactome"){
          erg<-"c2.cp.reactome.v2024.1.Hs.entrez.gmt"%in%list.files()
        }
        if(input$GOATDatabase=="Hallmark"){
          erg<-"h.all.v2024.1.Hs.entrez.gmt"%in%list.files()
        }
        if(input$GOATDatabase=="Wiki"){
          erg<-"c2.cp.wikipathways.v2024.1.Hs.entrez.gmt"%in%list.files()
        }
        if(input$GOATDatabase%in%c("GO","bader")){
          erg<-TRUE
        }
      }
      if(!erg){
        showModal(modalDialog(
          title = "Gmt file missing.",
          "The gmt file belonging to this database could not be found, please download from github.",
          easyClose = FALSE,
          footer = modalButton("OK")
        ))
        removeNotification(id)
        return(NULL)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
          entrez_id<-bitr(ttag$gene_id,fromType = "ENSEMBL", toType = c("ENTREZID"),
                          OrgDb = org.Hs.eg.db)
          genelist$gene<-NA
          m_id<-match(genelist$gene_id,entrez_id$ENSEMBL)
          genelist<-genelist[which(!is.na(m_id)),]
          genelist$gene<-entrez_id$ENTREZID[na.omit(m_id)]
          genelist<-genelist[!duplicated(genelist$gene),]
        }
        else if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="SYMBOL"){
          entrez_id<-bitr(ttag$gene_id,fromType = "SYMBOL", toType = c("ENTREZID"),
                          OrgDb = org.Hs.eg.db)
          genelist$gene<-NA
          m_id<-match(genelist$gene_id,entrez_id$SYMBOL)
          genelist<-genelist[which(!is.na(m_id)),]
          genelist$gene<-entrez_id$ENTREZID[na.omit(m_id)]
        }
        else{
          genelist$gene<-genelist$gene_id
        }
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
          entrez_id<-bitr(ttag$gene_id,fromType = "ENSEMBL", toType = c("ENTREZID"),
                          OrgDb = org.Mm.eg.db)
          genelist$gene<-NA
          m_id<-match(genelist$gene_id,entrez_id$ENSEMBL)
          genelist<-genelist[which(!is.na(m_id)),]
          genelist$gene<-entrez_id$ENTREZID[na.omit(m_id)]
          genelist<-genelist[!duplicated(genelist$gene),]
        }
        else if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="SYMBOL"){
          entrez_id<-bitr(ttag$gene_id,fromType = "SYMBOL", toType = c("ENTREZID"),
                          OrgDb = org.Mm.eg.db)
          genelist$gene<-NA
          m_id<-match(genelist$gene_id,entrez_id$SYMBOL)
          genelist<-genelist[which(!is.na(m_id)),]
          genelist$gene<-entrez_id$ENTREZID[na.omit(m_id)]
        }
        else{
          genelist$gene<-genelist$gene_id
        }
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        if(input$GOATDatabase=="Hallmark"){
          genesets_asis<-load_genesets_gmtfile("mh.all.v2024.1.Mm.entrez.gmt","Hallmark")
        }
        if(input$GOATDatabase=="Reactome"){
          genesets_asis<-load_genesets_gmtfile("m2.cp.reactome.v2024.1.Mm.entrez.gmt","Reactome")
        }
        if(input$GOATDatabase=="Wiki"){
          genesets_asis<-load_genesets_gmtfile("m2.cp.wikipathways.v2024.1.Mm.entrez.gmt","Wiki")
        }
        if(input$GOATDatabase=="bader"){
          url <- "https://download.baderlab.org/EM_Genesets/current_release/Mouse/entrezgene/"
          gmt.file <- gmt_file_on_http_server(url)
          msigdbr_t2g <- try(clusterProfiler::read.gmt(paste0(url, gmt.file)),silent=T)
          if(class(msigdbr_t2g)=="try-error"){
            showModal(modalDialog(
              title = "No internet connection",
              "The download of the pathway database failed. Please check your R internet connection by typing",
              easyClose = FALSE,
              footer = modalButton("OK")
            ))
            return(NULL)
          }
          genesets_asis<- msigdbr_t2g %>%
            group_by(term) %>%
            summarise(
              genes = list(gene),  # Store genes as a list
              ngenes = n(),        # Count the number of genes per term
              .groups = "drop"
            ) %>%
            rename(id = term)
          genesets_asis$source_version=gmt.file
          genesets_asis$source="bader"
          genesets_asis$id<-as.character(genesets_asis$id)
          genesets_asis <- genesets_asis %>%
            mutate(name = str_extract(id, "^[^%]+"))
        }
        if(input$GOATDatabase=="GO"){
            msigdb_data <- msigdbr(species = "Mus musculus", category = "C5")
            if(!"gs_exact_source"%in%colnames(msigdb_data)){
              msigdb_data$gs_exact_source<- sub(".*/", "", msigdb_data$gs_url)
            }
            # Format the data to get GO term, description, and gene lists
            genesets_asis <- msigdb_data %>%
              dplyr::select(gs_name, gs_geoid,gs_description, gene_symbol,entrez_gene,gs_exact_source,gs_url) %>%
              dplyr::group_by(gs_name, gs_description) %>%
              dplyr::summarise(genes = list(entrez_gene),source=gs_url,
                               source_version=gs_exact_source,
                               name=gs_name, id = gs_exact_source,symbol_name =gene_symbol, .groups = "drop") %>%
              mutate(name = str_extract(name, "_.*") %>%          # Extract from the first "_" onward
                       str_remove("^_") %>%              # Remove the leading "_"
                       str_replace_all("_", " ")) 
            genesets_asis<-genesets_asis[!duplicated(genesets_asis$id),]
            genesets_asis$genes <- lapply(genesets_asis$genes, function(x) as.character(na.omit(x)))
            genesets_asis$ngenes<-as.integer(sapply(genesets_asis$genes,function(z){
              return(length(z))
            }))
            rm(msigdb_data)
        }
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        if(input$GOATDatabase=="Hallmark"){
          genesets_asis<-load_genesets_gmtfile("h.all.v2024.1.Hs.entrez.gmt","Hallmark")
        }
        if(input$GOATDatabase=="Reactome"){
          genesets_asis<-load_genesets_gmtfile("c2.cp.reactome.v2024.1.Hs.entrez.gmt","Reactome")
        }
        if(input$GOATDatabase=="Wiki"){
          genesets_asis<-load_genesets_gmtfile("c2.cp.wikipathways.v2024.1.Hs.entrez.gmt","Wiki")
        }
        if(input$GOATDatabase=="bader"){
          url <- "https://download.baderlab.org/EM_Genesets/current_release/Human/entrezgene/"
          gmt.file <- gmt_file_on_http_server_entrez(url)
          msigdbr_t2g <- try(clusterProfiler::read.gmt(paste0(url, gmt.file)),silent=T)
          if(class(msigdbr_t2g)=="try-error"){
            showModal(modalDialog(
              title = "No internet connection",
              "The download of the pathway database failed. Please check your R internet connection by typing",
              easyClose = FALSE,
              footer = modalButton("OK")
            ))
            return(NULL)
          }
          genesets_asis<- msigdbr_t2g %>%
            group_by(term) %>%
            summarise(
              genes = list(gene),  # Store genes as a list
              ngenes = n(),        # Count the number of genes per term
              .groups = "drop"
            ) %>%
            rename(id = term)
          genesets_asis$source_version=gmt.file
          genesets_asis$source="bader"
          genesets_asis$id<-as.character(genesets_asis$id)
          w_d<-gregexpr("\\%", genesets_asis$id)
          genesets_asis <- genesets_asis %>%
            mutate(name = str_extract(id, "^[^%]+"))
        }
        if(input$GOATDatabase=="GO"){
            msigdb_data <- msigdbr(species = "Homo sapiens", category = "C5")
            if(!"gs_exact_source"%in%colnames(msigdb_data)){
              msigdb_data$gs_exact_source<- sub(".*/", "", msigdb_data$gs_url)
            }
            # Format the data to get GO term, description, and gene lists
            genesets_asis <- msigdb_data %>%
              dplyr::select(gs_name, gs_geoid,gs_description, gene_symbol,entrez_gene,gs_exact_source,gs_url) %>%
              dplyr::group_by(gs_name, gs_description) %>%
              dplyr::summarise(genes = list(entrez_gene),source=gs_url,
                               source_version=gs_exact_source,
                               name=gs_name, id = gs_exact_source,symbol_name =gene_symbol, .groups = "drop") %>%
              mutate(name = str_extract(name, "_.*") %>%          # Extract from the first "_" onward
                       str_remove("^_") %>%              # Remove the leading "_"
                       str_replace_all("_", " ")) 
            genesets_asis<-genesets_asis[!duplicated(genesets_asis$id),]
            genesets_asis$genes <- lapply(genesets_asis$genes, function(x) as.character(na.omit(x)))
            genesets_asis$ngenes<-as.integer(sapply(genesets_asis$genes,function(z){
              return(length(z))
            }))
            rm(msigdb_data)
        }
      }
    }
    genelist<-genelist[which(!is.na(genelist$logFC)),]
    genesets_filtered = filter_genesets(genesets_asis, genelist, min_overlap = input$minGSSizeGOAT, max_overlap = input$maxGSSizeGOAT)
    result<-test_genesets(genesets_filtered, genelist, method = "goat",
                          score_type = "effectsize", padj_method = "BH", padj_cutoff = 0.05)
    GOAT_analysis_r(result)
    GOAT_analysis_r2(result)
    goatr<-goat_results()
    goatr[[input$nameGOATresults]]<-result
    goat_results(goatr)
    genelist_res<-genelist_results()
    genelist_res[[input$nameGOATresults]]<-genelist
    genelist_results(genelist_res)
    metadata<-metadata()
    if(is.null(metadata[["GOAT"]][["complete"]])){
      metadata[["GOAT"]][["complete"]]<-data.frame("name"=input$nameGOATresults,"database"=input$GOATDatabase,"deg_analysis"=input$GOAT_degname,"minGSSize" = input$minGSSizeGOAT,"maxGSSize" = input$maxGSSizeGOAT)
    }
    else{
      if(length(w<-which(metadata[["GOAT"]][["complete"]]$name==input$nameGOATresults))==0){
        metadata[["GOAT"]][["complete"]]<-rbind(metadata[["GOAT"]][["complete"]],data.frame("name"=input$nameGOATresults,"database"=input$GOATDatabase,"deg_analysis"=input$GOAT_degname,"minGSSize" = input$minGSSizeGOAT,"maxGSSize" = input$maxGSSizeGOAT))
      }
      else{
        metadata[["GOAT"]][["complete"]][w,]<-data.frame("name"=input$nameGOATresults,"database"=input$GOATDatabase,"deg_analysis"=input$GOAT_degname,"minGSSize" = input$minGSSizeGOAT,"maxGSSize" = input$maxGSSizeGOAT)
      }
    } 
    norm_dataset<-metadata$deg[[input$GOAT_degname]]$normalized.dataset
    raw_dataset<-metadata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    if(is.null(metadata[["raw_data"]][[raw_dataset]][["goat"]])){
      metadata[["raw_data"]][[raw_dataset]][["goat"]]<-data.frame("goat_name"=input$nameGOATresults)
    }
    else{
      metadata[["raw_data"]][[raw_dataset]][["goat"]]<-rbind(metadata[["raw_data"]][[raw_dataset]][["goat"]],
                                                                data.frame("goat_name"=input$nameGOATresults))
      
    }
    metadata(metadata)
    removeNotification(id)
    }
    
  })
  
  observeEvent(input$goat_actionbutton_plot,{
    goat_result<-goat_results()[[input$nameGOATresults]]
    goat_result$source<-metadata()$GOAT$complete$database[which(metadata()$GOAT$complete$name==input$nameGOATresults)]
    if(length(which(goat_result$pvalue_adjust<input$goat_p_border))==0){
      showModal(modalDialog(
        title = "No pathway passing threshold",
        paste("No pathway passes the pvalue border of ",input$goat_p_border,sep=""),
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      return(NULL)
    }
    pl<-plot_lollipop(goat_result, NA, topn = input$goat_topn, plot_type = input$goat_plot_type, score_xaxis = "minlogp", score_color = "updown",padj_cutoff = input$goat_p_border)
    plotdata<-plotdata()
    plotdata[["goat"]][[input$selectgoat]][["lolli"]][["stratified"]]<-pl
    plotdata(plotdata)
    output$goat_plot <- renderUI({
      plot_list <- names(pl) # Names of the list elements
      
      # Organize the plots into a 2x2 grid (or more if needed)
      rows <- split(plot_list, ceiling(seq_along(plot_list) / 2)) # 2 plots per row
      grid <- lapply(rows, function(row) {
        fixedRow(
          lapply(row, function(name) {
            column(12, # 6 out of 12 columns per plot for 2 per row
                   tagList(
                     h4(name), # Title of the plot
                     plotOutput(outputId = paste0("plot_", name))
                   ))
          })
        )
      })
      do.call(tagList, grid)
    })
    
    # Render each plot dynamically
    lapply(names(pl), function(name) {
      output[[paste0("plot_", name)]] <- renderPlot({
        pl[[name]] # Retrieve and render the ggplot
      })
    })
    
  })


  observeEvent(input$actionButtom5,{
    id<-showNotification(paste("Run GSEA analysis"),duration=NULL,closeButton=FALSE)
    mdata<-metadata()
    if(length(w<-which(mdata[["GSEA"]][["complete"]]$name==input$namegsearesults))>0){
      showModal(modalDialog(
        title = "Error: name already assigned",
        "There is already a GSEA result with the provided name. Please correct it before proceeding.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      # Exit the function to stop further execution
      return(NULL)
    }
    norm_dataset<-mdata$deg[[input$gsea_degname]]$normalized.dataset
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    metadata<-metadata()
    erg<-FALSE
    if(length(which(metadata$GSEA$complete$deg_analysis==input$gsea_degname))>0){
      td<-data.frame("name"=input$namegsearesults,"database"=input$GSEADatabase,"deg_analysis"=input$gsea_degname,"minGSSize" = input$minGSSize,"maxGSSize" = input$maxGSSize)
      erg<-sapply(which(metadata$GSEA$complete$deg_analysis==input$gsea_degname),function(z){
        if(all(is.na(td[1,2:5])==is.na(metadata$GSEA$complete[z,2:5]))){
          if(all(na.omit(td[1,2:5])==na.omit(metadata$GSEA$complete[z,2:5]))){
            return(TRUE)
          }
          else{
            return(FALSE)
          }
        }
        else{
          FALSE
        }
      })
    }
    if(any(erg)){
      showModal(modalDialog(
        title = "Analysis Already Done",
        "The analysis for these parameters has already been performed.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
      return(NULL)
    }
  ttag<-degdata()[[input$gsea_degname]]%>%
    data.frame()
  ttag$genes<-str_split_i(ttag$genes, "\\.", 1)
  colnames(ttag)[1]<-"gene_id"
  if(input$GSEADatabase=="msigdb"){
    databases<- c("Hallmark","Cytogenic bands","Perturbations",
                  "Canonical pathways","BioCarta","KEGG","PID",
                  "Reactome","miRNA targets","TF targets","Cancer gene neighborhoods",
                  "Cancer modules","Oncogenic signatures",
                  "Immunological signatures","Cell Type signatures")
    msigdb_name<-c("H","C1","C2:CGP","C2:CP","C2:CP:BIOCARTA","C2:CP:BIOCARTA",
                   "C2:CP:PID","C2:CP:REACTOME","C3:MIR","C3:TFT","C4:CGN","C4:CGN","C6","C7","C8")
    val_use<-c("")
    for(i in 1:length(databases)){
      if(databases[i]%in%input$GSEADatabasemsigdb){
        val_use<-c(val_use,msigdb_name[i])
      }
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
        msigdbr_t2g <- msigdbr::msigdbr(species = "Mus musculus") %>%
          dplyr::filter(gs_subcat %in% val_use) %>% dplyr::select(gs_name, ensembl_gene)                       }
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENTREZID"){
        msigdbr_t2g <- msigdbr::msigdbr(species = "Mus musculus") %>%
          dplyr::filter(gs_subcat %in% val_use) %>% dplyr::select(gs_name, entrez_gene)                       }
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
        msigdbr_t2g <- msigdbr::msigdbr(species = "Homo sapiens") %>%
          dplyr::filter(gs_subcat %in% val_use) %>% dplyr::select(gs_name, ensembl_gene)                       
      }
      if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENTREZID"){
        msigdbr_t2g <- msigdbr::msigdbr(species = "Homo sapiens") %>%
          dplyr::filter(gs_subcat %in% val_use) %>% dplyr::select(gs_name, entrez_gene)                       }
    }
  }
  if(input$GSEADatabase=="bader"){
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
      url <- "https://download.baderlab.org/EM_Genesets/current_release/Mouse/symbol/"
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
      url <- "https://download.baderlab.org/EM_Genesets/current_release/Human/symbol/"
    }
    gmt.file <- gmt_file_on_http_server(url)
    msigdbr_t2g <- try(clusterProfiler::read.gmt(paste0(url, gmt.file)))
    if(any(class(msigdbr_t2g)=="try-error")){
      showModal(modalDialog(
        title = "No internet connection",
        "The download of the pathway database failed. Please check your R internet connection.",
        easyClose = FALSE,
        footer = modalButton("OK")
      ))
      removeNotification(id)
      return(NULL)
    }
    
    if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENSEMBL"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        w_incl<-bitr(ttag$gene_id,fromType = "ENSEMBL", toType = c("SYMBOL"),
                     OrgDb = org.Mm.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        w_incl<-bitr(ttag$gene_id,fromType = "ENSEMBL", toType = c("SYMBOL"),
                     OrgDb = org.Hs.eg.db)
      }
      ttag<-full_join(ttag,w_incl,by=c("gene_id"="ENSEMBL"))
      ttag<-ttag[which(!is.na(ttag$SYMBOL)),]
      ttag$gene_id<-ttag$SYMBOL
    }
    if(mdata$raw_data[[raw_dataset]]$upload$gene_type=="ENTREZID"){
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        w_incl<-bitr(ttag$gene_id,fromType = "ENTREZID", toType = c("SYMBOL"),
                     OrgDb = org.Mm.eg.db)
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        w_incl<-bitr(ttag$gene_id,fromType = "ENTREZID", toType = c("SYMBOL"),
                     OrgDb = org.Hs.eg.db)
      }
      ttag<-full_join(ttag,w_incl,by=c("gene_id"="ENTREZID"))
      ttag<-ttag[which(!is.na(ttag$SYMBOL)),]
      ttag$gene_id<-ttag$SYMBOL
    }
  }
  w_rm<-which(as.data.frame(table(ttag$gene_id))$Freq>1)
  w_rm_fin<-NULL
  if(length(w_rm)>0 & !is.null(ttag$logCPM)){
    for(i in 1:length(w_rm)){
      w_nam<-as.data.frame(table(ttag$gene_id))[w_rm[i],1]
      w_nam_dat<-which(ttag$gene_id==w_nam)
      w_nam_dat_fin<-which(ttag$logCPM[w_nam_dat]==max(ttag$logCPM[w_nam_dat]))
      w_rm_fin<-c(w_rm_fin,w_nam_dat[-w_nam_dat_fin])
    }
    ttag<-ttag[-w_rm_fin,]
  }
  else if(length(w_rm)>0){
    ttag<-ttag[!duplicated(ttag$gene_id),]
  }
  genelist <- ttag$logFC %>% `names<-`(ttag$gene_id) %>% sort(decreasing = TRUE)
  if(input$GSEADatabase!="GO"){
    gene_list(genelist)
    term_2_gene(msigdbr_t2g)
    gse <- GSEA(geneList = genelist,
                TERM2GENE = msigdbr_t2g,
                verbose = FALSE,
                minGSSize = input$minGSSize,
                maxGSSize = input$maxGSSize,
                eps = 1e-20,
                nPermSimple = 10000,pvalueCutoff = 1)
  }
  if(input$GSEADatabase=="GO"){
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
      gse<-gseGO(geneList = genelist,ont="ALL",OrgDb="org.Hs.eg.db",
                 keyType = mdata$raw_data[[raw_dataset]]$upload$gene_type,minGSSize = input$minGSSize,
                 maxGSSize = input$maxGSSize,pvalueCutoff = 1.1
      )
    }
    if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
      gse<-gseGO(geneList = genelist,ont="ALL",OrgDb="org.Mm.eg.db",
                 keyType = mdata$raw_data[[raw_dataset]]$upload$gene_type,minGSSize = input$minGSSize,
                 maxGSSize = input$maxGSSize
      )
    }
    GSEA_analysis_r2(gse)
  }
  if(input$GSEADatabase=="msigdb"){
    colnames(gse@result)[which(colnames(gse@result)=="qvalues")]<-"qvalue"
    GSEA_analysis_r2(gse)
  }
  if(input$GSEADatabase=="bader"){
    w_d<-gregexpr("\\%", gse@result$Description)
    gse@result<-add_column(gse@result,"database"=rep(NA,nrow(gse@result)),.after=1)
    for(i in 1:length(gse@result$ID)){
      if(length(w_d[[i]])==1)next
      gse@result$Description[i]<-substring(gse@result$Description[i],1,w_d[[i]][1]-1)
      gse@result$database[i]<-substring(gse@result$ID[i],w_d[[i]][1]+1,w_d[[i]][2]-1)
    }
    GSEA_analysis_r2(gse)
    for(i in 1:length(gse@result$ID)){
      if(length(w_d[[i]])==1)next
      gse@result$ID[i]<-substring(gse@result$ID[i],w_d[[i]][2]+1,nchar(gse@result$ID[i]))
    }
    
  }
  GSEA_analysis_r(gse)
  gsear<-gsea_results()
  gsear[[input$namegsearesults]]<-gse
  gsea_results(gsear)
  metadata<-metadata()
  if(is.null(metadata[["GSEA"]][["complete"]])){
    metadata[["GSEA"]][["complete"]]<-data.frame("name"=input$namegsearesults,"database"=input$GSEADatabase,"deg_analysis"=input$gsea_degname,"minGSSize" = input$minGSSize,"maxGSSize" = input$maxGSSize)
  }
  else{
    if(length(w<-which(metadata[["GSEA"]][["complete"]]$name==input$namegsearesults))==0){
      metadata[["GSEA"]][["complete"]]<-rbind(metadata[["GSEA"]][["complete"]],data.frame("name"=input$namegsearesults,"database"=input$GSEADatabase,"deg_analysis"=input$gsea_degname,"minGSSize" = input$minGSSize,"maxGSSize" = input$maxGSSize))
    }
    else{
      metadata[["GSEA"]][["complete"]][w,]<-data.frame("name"=input$namegsearesults,"database"=input$GSEADatabase,"deg_analysis"=input$gsea_degname,"minGSSize" = input$minGSSize,"maxGSSize" = input$maxGSSize)
    }
  } 
  norm_dataset<-metadata$deg[[input$gsea_degname]]$normalized.dataset
  raw_dataset<-metadata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
  if(is.null(metadata[["raw_data"]][[raw_dataset]][["gsea"]])){
    metadata[["raw_data"]][[raw_dataset]][["gsea"]]<-data.frame("gsea_name"=input$namegsearesults)
  }
  else{
    metadata[["raw_data"]][[raw_dataset]][["gsea"]]<-rbind(metadata[["raw_data"]][[raw_dataset]][["gsea"]],
                                                                data.frame("gsea_name"=input$namegsearesults))
    
  }
  metadata(metadata)
  removeNotification(id)

    })
  output$ShowDataTrt<-DT::renderDataTable({
    dat_set<-actual_data_set()
    w1<-which(colnames(dat_set)==input$SelectedColumn) 
    w2<-which(colnames(dat_set)==input$SelectedColumnLast)
    w3<-which(colnames(dat_set)==input$SelectedGene1)
    dat_set<-dat_set[,c(w3,w1:w2)]
    return(dat_set)
  })
  
  observe({
    updateSelectInput(session, "chooseVisseResult",
                      choices = names(visse_results()))
  })
    
  # Dynamically render the plots
  output$plotContainer <- renderUI({
    req(input$chooseVisseResult)
    
    plots <- visse_results()[[input$chooseVisseResult]]$plots
    
    if (is.null(plots)) {
      return("No plots available for the selected result.")
    }
    
    # Create a list of plot outputs
    plot_ui <- lapply(names(plots), function(plot_name) {
      column(
        width = 6, # Adjust the width as needed (6 means 2 plots per row)
        plotOutput(outputId = paste0("plot_", plot_name))
      )
    })
    
    # Wrap the plots in a fluidRow
    do.call(fluidRow, plot_ui)
  })
  
  # Generate plot outputs dynamically
  observe({
    req(input$chooseVisseResult)
    
    plots <- visse_results()[[input$chooseVisseResult]]$plots
    
    lapply(names(plots), function(plot_name) {
      output[[paste0("plot_", plot_name)]] <- renderPlot({
        plots[[plot_name]]
      })
    })
  })
  output$ShowVisseResultPathway<-DT::renderDataTable({
    return(visse_results()[[input$chooseVisseResult]]$data$cluster_pathway)
  })
  output$EnrichmentAnalysis<-DT::renderDataTable({
    as.data.frame(or_results()[[input$enrichedpathwayobj]]@result)
  })
  observeEvent(input$actionButtom4,{
    SR3335.ego.bp<- as.data.frame(or_results()[[input$enrichedpathwayobj]]@result)
    name_descr_pathw<-unlist(strsplit(input$nameVecBubblePlot,","))
    if(input$nameDescrPathw){
      if(input$BubblePlotOnlyFirstN){
        d1<-dplyr::filter(SR3335.ego.bp, 
                   Description %in% name_descr_pathw)[1:min(length(name_descr_pathw),input$nBubblePlot),]
      }
      else{
        d1<-dplyr::filter(SR3335.ego.bp, 
                   Description %in% name_descr_pathw) 
      }
    }
    else{
      if(input$BubblePlotOnlyFirstN){
        d1<-SR3335.ego.bp[1:input$nBubblePlot,]
      }
      else{
        d1<-SR3335.ego.bp
      }
    }
    gR_num<-strsplit(d1$GeneRatio,"/")
    bG_num<-strsplit(d1$BgRatio,"/")
    for(i in 1:nrow(d1)){
      d1$GeneRatio_num[i]<-as.numeric(gR_num[[i]][1])/as.numeric(bG_num[[i]][1])*100
    }
    d1<-d1[sort.int(d1$GeneRatio_num,index.return = T,decreasing = F)$ix,]
    if(input$addbubbleplotgo){
      pl<-eval(parse(text = input$addbubbleplotgotext))
    }
    else{
      if(input$pvalorqvalBubblePlot=="qvalue"){
        pl<-ggplot(data = d1,
                   aes(x=GeneRatio_num, y=fct_reorder(Description, GeneRatio_num), colour = qvalue,
                       size = Count))+geom_point()+
          labs(x = "Gene Ratio (%)", y = NULL)+
          scale_size_continuous(range = c(input$rangeLBubblePlot, input$rangeHBubblePlot), limits = c(min(d1$Count), max(d1$Count)))+
          scale_x_continuous(limits = c(input$rangeLBubblePlotX, input$rangeHBubblePlotX))+
          scale_color_material("green", reverse =T, limits = c(input$pValLBubblePlot, input$pValHBubblePlot))+
          theme_bw()+xlim(max(min(d1$GeneRatio_num),0),min(max(d1$GeneRatio_num),100))+
        theme(
          axis.title = element_text(face = "bold", size = input$SizeAxisText),
          axis.text = element_text(face = "bold", size = input$SizeAxisText),
          axis.title.x = element_text(size = input$SizeAxisLabels),
          axis.title.y = element_text(size = input$SizeAxisLabels),
          axis.text.x = element_text(size = input$SizeAxisText),
          axis.text.y = element_text(size = input$SizeAxisText),
          legend.title = element_text(face = "bold", size = input$SizeLegendLabel),
          legend.text = element_text(size = input$SizeLegendText)
        )
      }
      if(input$pvalorqvalBubblePlot=="pvalue"){
        pl<-ggplot(data = d1,
                   aes(x=GeneRatio_num, y=fct_reorder(Description, GeneRatio_num), colour = p.adjust,
                       size = Count))+
          labs(x = "Gene Ratio (%)", y = "GOBP gene sets")+
          scale_size_continuous(range = c(input$rangeLBubblePlot, input$rangeHBubblePlot), limits = c(min(d1$Count), max(d1$Count)))+
          scale_x_continuous(limits = c(input$rangeLBubblePlotX, input$rangeHBubblePlotX))+
          scale_color_material("green", reverse =T, limits = c(input$pValLBubblePlot, input$pValHBubblePlot))+
          theme(
            axis.title = element_text(face = "bold", size = input$SizeAxisText),
            axis.text = element_text(face = "bold", size = input$SizeAxisText),
            axis.title.x = element_text(size = input$SizeAxisLabels),
            axis.title.y = element_text(size = input$SizeAxisLabels),
            axis.text.x = element_text(size = input$SizeAxisText),
            axis.text.y = element_text(size = input$SizeAxisText),
            legend.title = element_text(face = "bold", size = input$SizeLegendLabel),
            legend.text = element_text(size = input$SizeLegendText)
          )+
          geom_point()+
          theme_bw()+xlim(max(min(d1$GeneRatio_num)-1,0),min(max(d1$GeneRatio_num)+1,100))
      }
    }
    pl_list<-list()
    
    pl_list[[1]]<-pl
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("bubbleplot_go.pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("bubbleplot_go.jpeg",sep=""),width=input$widthgob,height=input$heightgob)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("bubbleplot_go.bmp",sep=""),width=input$widthgob,height=input$heightgob)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("bubbleplot_go.tiff",sep=""),width=input$widthgob,height=input$heightgob)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    BubblePlot_r(pl)
    plotdata<-plotdata()
    plotdata[["go"]][[input$enrichedpathwayobj]][["Bubbleplot"]]<-pl
    plotdata(plotdata)
    output$BubblePlot <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plot", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plot", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgob, width = input$widthgob)
    })
    pl
  }
  )
  observeEvent(input$actionButtonBubblePlotGOAT,{
    goat_file<-goat_results()[[input$selectgoat]]
    goat_file$logodds_ratio<-log(goat_file$score_oddsratio)
    if(input$nameDescrPathwgoat){
      if(any(!unlist(strsplit(input$nameVecBubblePlotgoat,","))%in%goat_file$id)){
        w<-which(!unlist(strsplit(input$nameVecBubblePlotgoat,","))%in%goat_file$id)
        showModal(modalDialog(
          title = "Some pathway terms do not match id values.",
          paste("The following terms do not match ids:",paste(unlist(strsplit(input$nameVecBubblePlotgoat,","))[w],collapse=",")),
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        return(NULL)
      }
      goat_file_red<-goat_file[which(goat_file$id%in%unlist(strsplit(input$nameVecBubblePlotgoat,","))),]
    }
    else{
      goat_file_red<-goat_file[na.omit(which(goat_file$pvalue_adjust<input$goatbubble_pvalue)[1:input$goatbubble_number]),]
    }
    if(nrow(goat_file_red)==0){
      showModal(modalDialog(
        title = "No term matched the id.",
        "There was no term found that matched your id.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
    }
    pl <- ggplot(data = goat_file_red,
                 aes(x = score_oddsratio, y = fct_reorder(name, score_oddsratio), colour = pvalue_adjust)) +
      geom_point(size = 5) +
      labs(x = "DE gene score odds ratio", y = NULL) +
      scale_x_continuous(limits = c(min(goat_file_red$score_oddsratio), max(goat_file_red$score_oddsratio))) +
      scale_color_material("red", reverse = TRUE, limits = c(0, 0.05)) +
      theme_bw() +
      theme(
        axis.title = element_text(face = "bold", size = 16),
        axis.text = element_text(face = "bold", size = 16),
        axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        legend.title = element_text(face = "bold", size = 14),
        legend.text = element_text(size = 14),
        legend.spacing = unit(0.5, "cm")  # Adjust the distance between legend title and labels
      )
    pl$labels$colour <- "adj p-value"
    plotdata<-plotdata()
    plotdata[["goat"]][[input$selectgoat]][["Bubbleplot"]]<-pl
    plotdata(plotdata)
    pl_list<-list(pl)
    output$BubblePlotGOAT <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plot", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plot", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgoatb, width = input$widthgoatb)
    })
    })
  observeEvent(input$actionButtomHeatmap2,{
    mdata<-metadata()
    zaehler_plot<-1
    pl_list<-list()
    ER<-or_results()[[input$enrichedpathwayobj]]
    norm_data<-metadata()[["deg"]][[metadata()[["OR"]][[input$enrichedpathwayobj]]$deg_analysis]]$normalized.dataset
    raw_data<-metadata()$datasets[[norm_data]]$parameter$original.dataset
    raw_dataset<-raw_data
    w1<-which(colnames(raw_data()[[raw_data]])==metadata()[["raw_data"]][[raw_data]]$upload$first_sample_column)
    w2<-which(colnames(raw_data()[[raw_data]])==metadata()[["raw_data"]][[raw_data]]$upload$last_sample_column)
    datset<-data_results()[[metadata()[["deg"]][[metadata()[["OR"]][[input$enrichedpathwayobj]]$deg_analysis]]$normalized.dataset]]
    treatment<-metadata()[["raw_data"]][[raw_data]]$upload$treatment
    dat_set_names<-colnames(raw_data()[[raw_data]])[w1:w2]
    if(class(datset)=="DESeqDataSet"){
      RoraKO.heatmap<-as.data.frame(cbind(edgeR:::cpm(assay(datset), log = T),"genes"=rownames(assay(datset))))
    }
    else{
      RoraKO.heatmap<-as.data.frame(cbind(edgeR:::cpm(datset, log = T),"genes"=datset$genes))
    }
    w<-which(colnames(RoraKO.heatmap)%in%dat_set_names[w1:w2])
    for(j in unlist(strsplit(input$txtHeatmap2,","))){
      name_genes<-unlist(strsplit(gsub("/",",",ER@result$geneID[which(ER@result$ID==j)]),","))
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
        erg1<-try(name_genes %>%
                    bitr(.,fromType = "ENSEMBL", toType = c(input$typeHeatmap2),
                         OrgDb = org.Hs.eg.db),silent=TRUE)
        if(class(erg1)=="try-error"){
          erg1<-try(name_genes %>%
                      bitr(.,fromType = "ENTREZID", toType = c(input$typeHeatmap2),
                           OrgDb = org.Hs.eg.db),silent=TRUE)
          if(class(erg1)!="try-error"){
            name_genes<-erg1[,2][which(erg1[,1]%in%name_genes)]
          }
          else{
            erg1<-try(name_genes %>%
                        bitr(.,fromType = "SYMBOL", toType = c(input$typeHeatmap2),
                             OrgDb = org.Hs.eg.db),silent=TRUE)
            if(class(erg1)!="try-error"){
              name_genes<-erg1[,2][which(erg1[,1]%in%name_genes)]
            }
          }
        }
        else{
          name_genes<-erg1[,2][which(erg1[,1]%in%name_genes)]
        }
      }
      if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
        erg1<-try(name_genes %>%
                    bitr(.,fromType = "ENSEMBL", toType = c(input$typeHeatmap2),
                         OrgDb = org.Mm.eg.db),silent=TRUE)
        if(class(erg1)=="try-error"){
          erg1<-try(name_genes %>%
                      bitr(.,fromType = "ENTREZID", toType = c(input$typeHeatmap2),
                           OrgDb = org.Mm.eg.db),silent=TRUE)
          if(class(erg1)!="try-error"){
            name_genes<-erg1[,2][which(erg1[,1]%in%name_genes)]
          }
          else{
            erg1<-try(name_genes %>%
                        bitr(.,fromType = "SYMBOL", toType = c(input$typeHeatmap2),
                             OrgDb = org.Mm.eg.db),silent=TRUE)
            if(class(erg1)!="try-error"){
              name_genes<-erg1[,2][which(erg1[,1]%in%name_genes)]
            }
          }
        }
        else{
          name_genes<-erg1[,2][which(erg1[,1]%in%name_genes)]
        }
      }
      if(input$typeHeatmap2=="SYMBOL" & mdata$raw_data[[raw_dataset]]$upload$gene_type=="SYMBOL"){
        row.names(RoraKO.heatmap)<-RoraKO.heatmap$genes
        w1<-1
        w2<-ncol(RoraKO.heatmap)-1
        dat_pl<-pheatmap:::scale_rows(RoraKO.heatmap[which(RoraKO.heatmap$genes%in%name_genes),w])
      }
      else{
        row.names(RoraKO.heatmap)<-RoraKO.heatmap$genes
        if(mdata$raw_data[[raw_dataset]]$upload$species=="Human"){
          erg<-try(RoraKO.heatmap$genes %>%
                     bitr(.,fromType = mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                          OrgDb = org.Hs.eg.db),silent=TRUE)
        }
        if(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse"){
          erg<-try(RoraKO.heatmap$genes %>%
                     bitr(.,fromType =mdata$raw_data[[raw_dataset]]$upload$gene_type, toType = c("SYMBOL"),
                          OrgDb = org.Mm.eg.db),silent=TRUE)
        }
        erg<-erg[which(!duplicated(erg[,1]) & !duplicated(erg[,2])),]
        #row.names(RoraKO.heatmap)<-RoraKO.heatmap$
        w1<-1
        w2<-ncol(RoraKO.heatmap)-1
        if(input$typeHeatmap2=="SYMBOL"){
          w_id<-unlist(sapply(unlist(strsplit(name_genes,",")),function(x) which(erg$SYMBOL==x)))
        }
        if(input$typeHeatmap2=="ENSEMBL"){
          w_id<-unlist(lapply(unlist(strsplit(name_genes,",")),function(x) which(erg$ENSEMBL==x)))
        }
        if(input$typeHeatmap2=="ENTREZID"){
          w_id<-unlist(lapply(unlist(strsplit(name_genes,",")),function(x) which(erg$ENTREZID==x)))
        }
        nval<-unlist(lapply(erg[w_id,1],function(x)which(RoraKO.heatmap$genes==x)))
        for(i in 1:(ncol(RoraKO.heatmap)-1)){
          RoraKO.heatmap[,i]<-as.numeric(RoraKO.heatmap[,i])
        }
        dat_pl<-pheatmap:::scale_rows(RoraKO.heatmap[nval,w1:w2])
        row.names(dat_pl)<-erg[match(rownames(dat_pl),erg[,1]),2]
      }
      
      col_r<-c("#000003", "#3e0966", "#af315b", "#fac128", "#fcfea4")
      col_fun <- colorRampPalette(c("darkblue", "white", "red4"))
      col_order<-rep(NA,length(unlist(strsplit(treatment,","))))
      group_order<-rep(NA,length(unlist(strsplit(treatment,","))))
      group<-rep(NA,length(unlist(strsplit(treatment,","))))
      zaehler<-1
      unique_new<-unique(unlist(strsplit(treatment,",")))
      if(input$group_reordering2){
        Tab<-actual_group_ordering2()
        unique_new<-unique_new[Tab[,3]]
        group<-factor(group,levels=unique_new)
      }
      for(i in 1:length(unique_new)){
        w0<-which(unlist(strsplit(treatment,","))==unique_new[i])
        group[zaehler:(zaehler+length(w0)-1)]<-unique_new[i]
        group_order[c(zaehler:(zaehler+length(w0)-1))]<-w0
        zaehler<-zaehler+length(w0)
      }
      if(input$manuallyheatmapplot2){
        Pl<-eval(parse(text=input$ggplotcodeheatmap2))
      }
      else{
        Pl<-Heatmap(dat_pl[,group_order],name = "z-score",
                    col = col_fun(100), border = T,column_order=1:length(group_order),
                    row_title_gp = gpar(fontsize = 15, fontface = "bold"),column_split = group,column_title=j,
                    column_title_gp = gpar(fontsize = 15, fontface = "bold"),
                    heatmap_legend_param = list(labels_gp = gpar(fontsize = c(15)),title_gp=gpar(fontsize=15)))
      }
      pl_list[[zaehler_plot]]<-Pl
      zaehler_plot<-zaehler_plot+1
      heatmap_pl_r2(pl_list)
      plotdata<-plotdata()
      plotdata[["go"]][[input$enrichedpathwayobj]][["Heatmapl"]][[j]]<-Pl
      plotdata(plotdata)
      name_heatmap_2(c(name_heatmap_2,j))
      if(input$autosave){
        oldwd<-getwd()
        if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
          dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
        }
        setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
        if(input$TypePlotSave=="pdf"){
          pdf(paste("heatmap_",gsub(":","_",j),".pdf",sep=""))
          print(Pl)
          dev.off()
        }
        if(input$TypePlotSave=="jpeg"){
          jpeg(paste("heatmap_",j,".jpeg",sep=""),width=input$widthh,height=input$heighth)
          print(Pl)
          dev.off()
        }
        if(input$TypePlotSave=="bmp"){
          bmp(paste("heatmap_",j,".bmp",sep=""),width=input$widthh,height=input$heighth)
          print(Pl)
          dev.off()
        }
        if(input$TypePlotSave=="tiff"){
          tiff(paste("heatmap_",j,".tiff",sep=""),width=input$widthh,height=input$heighth)
          print(Pl)
          dev.off()
        }
        setwd(oldwd)
      }
    }
    output$heatmap_pl2 <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          column(width=round(12/input$numberheatmapsnextto,0),
                 plotOutput(paste0("plothe2", i),height = "100%", width = "100%")
          )
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plothe2", i)]] <- renderPlot({
        print(pl_list[[i]])
      }, height = input$heighth2, width = input$widthh2)
    })
    return(Pl)
  })
  
  BubblePlotGSEA<-observeEvent(input$actionButtom6,{
    SR3335.ego.bp<- as.data.frame(gsea_results()[[input$selectgsea]]@result)
    name_descr_pathw<-unlist(strsplit(input$nameVecBubblePlotGSEA,","))
    if(input$nameDescrPathwGSEA){
      if(input$BubblePlotOnlyFirstNGSEA){
        d1<-dplyr::filter(SR3335.ego.bp, 
                   Description %in% name_descr_pathw)[1:min(length(name_descr_pathw),input$nBubblePlotGSEA),]
      }
      else{
        d1<-dplyr::filter(SR3335.ego.bp, 
                   Description %in% name_descr_pathw) 
      }
    }
    else{
      if(input$BubblePlotOnlyFirstNGSEA){
        d1<-SR3335.ego.bp[1:input$nBubblePlotGSEA,]
      }
      else{
        d1<-SR3335.ego.bp
      }
    }
    d1$pvaluelog10<-(-log10(d1$pvalue))
    d1$qvaluelog10<-(-log10(d1$qvalue))
    d1$NESabs<-abs(d1$NES)
    d1$p_adjust<-d1$p.adjust
    if(input$bbplotgseapvalorqval=="pvalue"){
      pl<-ggplot(data = d1,
                 aes(x=NES, y=fct_reorder(Description, NES), colour = p_adjust,
                     size = NESabs))+
        labs(x = "NES", y = "")+
        scale_size_continuous(range = c(input$rangeLBubblePlotGSEA, 10), limits = c(input$limitsLBubblePlotGSEA, input$limitsHBubblePlotGSEA))+
        scale_x_continuous(limits = c(min(d1$NES), max(d1$NES)))+
        scale_color_material("red", reverse =T, limits = c(input$pValLBubblePlotGSEA, input$pValHBubblePlotGSEA))+
        geom_point()+
        theme_bw()+          
        theme(
          axis.title = element_text(face = "bold", size = input$SizeAxisTextGSEA),
          axis.text = element_text(face = "bold", size = input$SizeAxisTextGSEA),
          axis.title.x = element_text(size = input$SizeAxisLabelsGSEA),
          axis.title.y = element_text(size = input$SizeAxisLabelsGSEA),
          axis.text.x = element_text(size = input$SizeAxisTextGSEA),
          axis.text.y = element_text(size = input$SizeAxisTextGSEA),
          legend.title = element_text(face = "bold", size = input$SizeLegendLabelGSEA),
          legend.text = element_text(size = input$SizeLegendLabelGSEA)
        )
      pl$labels$colour<-"p-value"
      pl$labels$size<-"|NES|"
    }
    if(input$bbplotgseapvalorqval=="qvalue"){
      pl<-ggplot(data = d1,
                 aes(x=NES, y=fct_reorder(Description, NES), colour = qvalue,
                     size = NESabs))+geom_point()+
        labs(x = "NES", y = "")+
        scale_size_continuous(range = c(input$rangeLBubblePlotGSEA, input$rangeHBubblePlotGSEA), limits = c(input$limitsLBubblePlotGSEA, input$limitsHBubblePlotGSEA))+
        scale_x_continuous(limits = c(min(d1$NES), max(d1$NES)))+
        scale_color_material("red", reverse =T, limits = c(input$pValLBubblePlotGSEA, input$pValHBubblePlotGSEA))+
        geom_point()+
        theme_bw()+
        theme(
          axis.title = element_text(face = "bold", size = input$SizeAxisTextGSEA),
          axis.text = element_text(face = "bold", size = input$SizeAxisTextGSEA),
          axis.title.x = element_text(size = input$SizeAxisLabelsGSEA),
          axis.title.y = element_text(size = input$SizeAxisLabelsGSEA),
          axis.text.x = element_text(size = input$SizeAxisTextGSEA),
          axis.text.y = element_text(size = input$SizeAxisTextGSEA),
          legend.title = element_text(face = "bold", size = input$SizeLegendLabelGSEA),
          legend.text = element_text(size = input$SizeLegendLabelGSEA)
        )
      pl$labels$colour<-"q-value"
      pl$labels$size<-"|NES|"
    }
    pl_list<-list()
    if(input$addbubbleplotgsea){
      for(i in 1:length(pl_list)){
        pl<-eval(parse(text = input$addbubbleplotgseatext))
        if(input$bbplotgseapvalorqval=="qvalue"){
          pl$labels$colour<-"q-value"
        }
        if(input$bbplotgseapvalorqval=="pvalue"){
          pl$labels$colour<-"p-value"
        }
        pl$labels$size<-"|NES|"
      }
    }
    BubblePlotGSEA_r(pl)
    plotdata<-plotdata()
    plotdata[["gsea"]][[input$selectgsea]][["Bubbleplot"]]<-pl
    plotdata(plotdata)
    pl_list[[1]]<-pl
    output$BubblePlotGSEA <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotgsea", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotgsea", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgseab, width = input$widthgseab)
    })
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("bubbleplot_gsea.pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("bubbleplot_gsea.jpeg",sep=""),width=input$widthgseab,height=input$heightgseab)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("bubbleplot_gsea.bmp",sep=""),width=input$widthgseab,height=input$heightgseab)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("bubbleplot_gsea.tiff",sep=""),width=input$widthgseab,height=input$heightgseab)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    BubblePlotGSEA_r(pl)
    pl
  }
  )
  output$addrunningscoreplotgseatext <- renderUI({
    textAreaInput("addrunningscoreplotgseatext","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ridge plot. Automatic code used is:'gseaplot2(gsea,geneSetID = names(gsea@geneSets)[which(names(gsea@geneSets)==c(rownames(gsea@result)[which(gsea_results()[[input$selectgsea]]@result$ID==id)]))],title=gsea@result$Description[which(gsea_results()[[input$selectgsea]]@result$ID==id)])'",sep=""))  
      )
  })
  output$addridgeplotgseatext <- renderUI({
    textAreaInput("addridgeplotgseatext","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ridge plot. Automatic code used is:'ridgeplot(gsea_plot,showCategory = ",input$showcategoriesridge,") + labs(x = 'enrichment distribution')'",sep=""))  
      )
  })
  output$addemapplotgseatext <- renderUI({
    textAreaInput("addemapplotgseatext","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for enrichment map plot. Automatic code used is:'",ifelse(input$nameDescrPathwGSEA,paste("emapplot(pairwise_termsim(gsea_plot),showCategory=gsea_plot@result$Description[which(gsea_plot@result$Description%in%unlist(strsplit(",input$nameVecBubblePlotGSEA,",',')))],color=",input$coloremap,")'",sep=""),
                                                                                                    paste("emapplot(pairwise_termsim(gsea_plot),showCategory=",input$showcategoriesemap,",color='",input$coloremap,"')'",sep="")),sep=""))  
      )
  })
  output$addnetmapplotgseatext <- renderUI({
    textAreaInput("addnetmapplotgseatext","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for netmapplot. Automatic code used is:'", ifelse(input$nameDescrPathwGSEA,paste("enrichplot:::cnetplot(gsea_plot,showCategory=gsea_plot@result$Description[which(gsea_plot@result$Description%in%unlist(strsplit(",input$nameVecBubblePlotGSEA,"',')))],foldChange=foldchange,color.params=list(foldChange=foldchange,gene=TRUE),circular=",input$circularnetmap,",node_label='all',Layout='star')'",sep=""),
                                                                                            paste("enrichplot:::cnetplot(gsea_plot,showCategory=",input$showcategoriesnetmap,",foldChange=foldchange,color.params=list(foldChange=foldchange,gene=TRUE),circular=",input$circularnetmap,"node_label='all',Layout='star')'",sep="")),sep="")  
        ))
  })
  output$addbubbleplotgseatext <- renderUI({
    textAreaInput("addbubbleplotgseatext","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ggplot with continuous variables. Automatic code used is 'ggplot(data = d1,aes(x=NES, y=fct_reorder(Description, NES), colour =", input$bbplotgseapvalorqval,",size = NESabs))+geom_point()+labs(x = 'NES', y = 'GOBP gene sets')+scale_size_continuous(range = c(",input$rangeLBubblePlotGSEA,",", input$rangeHBubblePlotGSEA,"), limits = c(",input$limitsLBubblePlotGSEA,",", input$limitsHBubblePlotGSEA,"))+scale_x_continuous(limits = c(min(d1$NES), max(d1$NES)))+scale_color_material('red', reverse =T, limits = c(",input$pValLBubblePlotGSEA,",", input$pValHBubblePlotGSEA,"))+geom_point()+theme_bw()+theme(axis.title = element_text(face = 'bold', size = ",input$SizeAxisTextGSEA,"),axis.text = element_text(face = 'bold', size = ",input$SizeAxisTextGSEA,"),axis.title.x = element_text(size = ",input$SizeAxisLabelsGSEA,"),axis.title.y = element_text(size = ",input$SizeAxisLabelsGSEA,"),axis.text.x = element_text(size = ",input$SizeAxisTextGSEA,"),axis.text.y = element_text(size = ",input$SizeAxisTextGSEA,"),legend.title = element_text(face = 'bold', size = ",input$SizeLegendLabelGSEA,"),legend.text = element_text(size = ",input$SizeLegendLabelGSEA,"))'",sep=""))  
      )
  })
  output$ggplotcodevolanco <- renderUI({
    textAreaInput("ggplotcodevolanco","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ggplot. Automatic code used is 'ggplot(VP_ds, aes(x=logFC, y=-log10(FDR), label=Label))+geom_point(aes(color=DEG),  alpha=0.5, size=2.5, shape=20) + theme_bw()+scale_color_manual(values =c('black','red', 'green3')) +labs(x='log2 [fold change]',y='-log10 [FDR-value]', title='Volcano-Plot') +geom_hline(yintercept = -log10(input$pvaluelogFC), lty=4,col='black',lwd=0.75) +geom_vline(xintercept = c(-log2(input$log2valueTopTag), log2(input$log2valueTopTag)), lty=4,col='black',lwd=0.75)+theme(plot.title = element_text(hjust = 0.5, size = 24),legend.position = 'right',panel.grid=element_blank(), legend.title=element_text(size=16,face='bold'),legend.text= element_text(size=16,face='bold'),axis.title = element_text(size = 18,face='bold'), axis.text = element_text(size = 16,face='bold'))'",ifelse(input$textlabelvolcano,"+geom_text_repel(col='blue', box.padding = 0.5,max.overlaps = Inf)",""),sep=""))  
      )
  })
  output$ggplotcodebarplot <- renderUI({
    input_val<-ifelse(input$barplotmethod=="barplot","geom_bar(data=pl_mean_daten,aes(x=group,y=value),width=0.2,stat = 'identity', colour = 'grey', alpha = 0.8,fill='grey')",
                      ifelse(input$barplotmethod=="violinplot","geom_violin()",
                             ifelse(input$barplotmethod=="boxplot","geom_boxplot()")))
    textAreaInput("ggplotcodebarplot","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(ifelse(input$barplot_add_pvalue==F,paste("Provide full code for plot Automatic code used is 'ggplot(pl_daten, aes(x = treatment, y = value)) +",input_val,"+geom_point(position = position_jitter(width = 0.05),cex=3)+labs(x = 'Groups',y = genes_use[i])+ ylim(0-0.05,max(pl_daten$value+0.2))+theme_minimal()+theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))'",sep=""),
                        paste("Provide full code for plot Automatic code used is 'ggplot(pl_daten, aes(x = treatment, y = value)) +geom_bar(data=pl_mean_daten,aes(x=group,y=value),width=0.2,stat = 'identity', colour = 'grey', alpha = 0.8,fill='grey') +geom_point(position = position_jitter(width = 0.05),cex=3)+labs(x = 'Groups',y = genes_use[i])+ ylim(0-0.05,max(pl_daten$value+0.2))+theme_minimal()+theme(axis.title = element_text(size = 20), axis.text = element_text(size = 16))+ annotate('text', x = 1.5, y = max(pl_daten$value)+0.2, label = sprintf('p-value: %.8s', pvalue),vjust = 1, size = 8,fontface='bold')'",sep=""))
        )  
      )
  })
  output$ggplotcodeheatmap <- renderUI({
    textAreaInput("ggplotcodeheatmap","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ggplot. Automatic code used is: 'Heatmap(dat_pl[,group_order],name = 'z-score',col = col_fun(100), border = T,column_order=1:length(group_order),row_title_gp = gpar(fontsize = 15, fontface = 'bold'),column_split = group,column_title_gp = gpar(fontsize = 15, fontface = 'bold'),show_row_names = ",input$name_rowsheatman,",heatmap_legend_param = list(labels_gp = gpar(fontsize = c(15)),title_gp=gpar(fontsize=15)))'",sep=""))  
      )
  })
  output$ggplotcodeheatmap2 <- renderUI({
    textAreaInput("ggplotcodeheatmap2","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ggplot. Automatic code used is: 'Heatmap(dat_pl[,group_order],name = 'z-score',col = col_fun(100), border = T,column_order=1:length(group_order),row_title_gp = gpar(fontsize = 15, fontface = 'bold'),column_split = group,column_title_gp = gpar(fontsize = 15, fontface = 'bold'),column_title=j,heatmap_legend_param = list(labels_gp = gpar(fontsize = c(15)),title_gp=gpar(fontsize=15)))'",sep=""))  
      )
  })
  output$addbubbleplotgotext <- renderUI({
    textAreaInput("addbubbleplotgotext","ggplotcode",width='100%',rows=3)%>%
      tagList(
        helpText(paste("Provide full code for ggplot with continuous variables. Automatic code used is 'ggplot(data = d1,aes(x=GeneRatio_num, y=fct_reorder(Description, GeneRatio_num), colour = qvalue,size = Count))+geom_point()+labs(x = 'Gene Ratio (%)', y = 'GOBP gene sets')+xlim(max(min(d1$GeneRatio_num)-1,0),min(max(d1$GeneRatio_num)+1,100))+scale_size_continuous(range = c(",input$rangeLBubblePlot,",", input$rangeHBubblePlot,"), limits = c(",input$limitsLBubblePlot,",", input$limitsHBubblePlot,"))+scale_x_continuous(limits = c(",input$rangeLBubblePlotX,",",input$rangeHBubblePlotX,"))+scale_color_material('green', reverse =T, limits = c(input$pValLBubblePlot, input$pValHBubblePlot))+theme_bw()+theme(axis.title = element_text(face = 'bold', size = ",input$SizeAxisText,"),axis.text = element_text(face = 'bold', size =" ,input$SizeAxisText,"),axis.title.x = element_text(size = ",input$SizeAxisLabels,"),axis.title.y = element_text(size = ",input$SizeAxisLabels,"),axis.text.x = element_text(size =",input$SizeAxisText,"),axis.text.y = element_text(size = ",input$SizeAxisText,"),legend.title = element_text(face = 'bold', size = ",input$SizeLegendLabel,"),legend.text = element_text(size = ",input$SizeLegendText,"))'",sep=""))  
      )
  })
  observeEvent(input$actionButtom31,{
    gsea_plot<-gsea_results()[[input$selectgsea]]
    if(metadata()$GSEA$complete$database[which(metadata()$GSEA$complete$name==input$selectgsea)]=="bader"){
      gsea_plot <- enrichDF2enrichResult(enrichDF=gsea_plot@result, geneColname = "core_enrichment")
    }
    if(input$addemapplotgsea){
      pl<-eval(parse(text=input$addemapplotgseatext))
    }
    else{
      if(input$nameDescrPathwGSEA){
        pl<-emapplot(pairwise_termsim(gsea_plot),showCategory=gsea_plot@result$Description[which(
          gsea_plot@result$Description%in%unlist(strsplit(input$nameVecBubblePlotGSEA,",")))],
          color=input$coloremap)
      }
      else{
        pl<-emapplot(pairwise_termsim(gsea_plot),showCategory=input$showcategoriesemap,
                     color=input$coloremap)
      }
    }
    enrichmentmapGSEA_r(pl)
    plotdata<-plotdata()
    plotdata[["gsea"]][[input$selectgsea]][["enrichmentmap"]]<-pl
    plotdata(plotdata)
    pl_list<-list()
    pl_list[[1]]<-pl
    output$GSEA_analysis_enrichmentmapplot <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotgseaenrich", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotgseaenrich", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgseaenrich, width = input$widthgseaenrich)
    })
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("gsea_enrichmentplot.pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("gsea_enrichmentplot.jpeg",sep=""),width=input$widthgseaenrich,height=input$heightgseaenrich)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("gsea_enrichmentplot.bmp",sep=""),width=input$widthgseaenrich,height=input$heightgseaenrich)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("gsea_enrichmentplot.tiff",sep=""),width=input$widthgseaenrich,height=input$heightgseaenrich)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    pl
  }
  )
  
  observeEvent(input$actionButtom32,{
    gsea_plot<-gsea_results()[[input$selectgsea]]
    deg_res<-metadata()[["GSEA"]]$complete$deg_analysis[which(metadata()[["GSEA"]]$complete$name==input$selectgsea)]
    norm_res<-metadata()[["deg"]]$complete$normalized.dataset[which(metadata()[["deg"]]$complete$name==deg_res)]
    raw_res<-metadata()$datasets[[which(names(metadata()$datasets)==norm_res)]]$parameter$original.dataset
    species<-metadata()$datasets[[which(names(metadata()$datasets)==norm_res)]]$parameter$species
    species_conv<-ifelse(species=="Human","org.Hs.eg.db","org.Mm.eg.db")
    gene_type<-metadata()$raw_data[[raw_res]]$upload$gene_type
    #gsea_plot <- setReadable(gsea_plot_raw, species_conv,gene_type)
    foldchange<-gsea_plot@geneList
    if(metadata()$GSEA$complete$database[which(metadata()$GSEA$complete$name==input$selectgsea)]=="bader"){
      gsea_plot <- enrichDF2enrichResult(enrichDF=gsea_plot@result, geneColname = "core_enrichment")
    }
    #if(input$Species=="Human"){
    #  gsea_plot<-DOSE:::setReadable(gsea_results()[[input$selectgsea]],'org.Hs.eg.db', keyType="SYMBOL")
    #}
    #if(input$Species=="Mouse"){
    #  gsea_plot<-setReadable(gsea_results()[[input$selectgsea]],'org.Mm.eg.db', input$gene_id_name)
    #}
    #names(gsea_plot@geneList)<-names(get_genelist_r())
    if(input$addnetmapplotgsea){
      pl<-eval(parse(text=input$addnetmapplotgseatext))
    }
    else{
      if(input$nameDescrPathwGSEA){
        pl<-enrichplot:::cnetplot(gsea_plot,showCategory=gsea_plot@result$Description[which(
          gsea_plot@result$Description%in%unlist(strsplit(input$nameVecBubblePlotGSEA,",")))],
          foldChange=foldchange,
          color.params=list(foldChange=foldchange,gene=TRUE),circular=input$circularnetmap,
          node_label="all",
          Layout="star")
      }
      else{
        pl<-enrichplot::cnetplot(gsea_plot,showCategory=input$showcategoriesnetmap,
                                  color.params=list(foldChange=foldchange,gene=TRUE),circular=input$circularnetmap,
                                  node_label="all",
                                  Layout="star")
      }
    }
    netmapGSEA_r(pl)
    plotdata<-plotdata()
    plotdata[["gsea"]][[input$selectgsea]][["netmap_plot"]]<-pl
    plotdata(plotdata)
    pl_list<-list()
    pl_list[[1]]<-pl
    output$GSEA_analysis_netmapplot <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotgseaenetmap", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotgseaenetmap", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgseanetmap, width = input$widthgseanetmap)
    })
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("bubbleplot_gsea_netmap.pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("bubbleplot_gsea_netmap.jpeg",sep=""),width=input$widthgseanetmap,height=input$heightgseanetmap)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("bubbleplot_gsea_netmap.bmp",sep=""),width=input$widthgseanetmap,height=input$heightgseanetmap)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("bubbleplot_gsea_netmap.tiff",sep=""),width=input$widthgseanetmap,height=input$heightgseanetmap)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    print(pl)
  }
  )
  
  observeEvent(input$actionButtom34,{
    gsea_plot<-gsea_results()[[2]]
    if(metadata()$GSEA$complete$database[which(metadata()$GSEA$complete$name==input$selectgsea)]=="bader"){
      gsea_plot <- enrichDF2enrichResult(enrichDF=gsea_plot@result, geneColname = "core_enrichment")
    }
    if(input$addridgeplotgsea){
      pl<-eval(parse(text=input$addridgeplotgseatext))
    }
    else{
      pl<-enrichplot:::ridgeplot(gsea_plot,showCategory = as.numeric(input$showcategoriesridge)) + labs(x = "enrichment distribution")
    }
    ridgeplotGSEA_r(pl)
    plotdata<-plotdata()
    plotdata[["gsea"]][[input$selectgsea]][["ridge_plot"]]<-pl
    plotdata(plotdata)
    pl_list<-list()
    pl_list[[1]]<-pl
    output$ridgeplotGSEA <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotgseaeridge", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotgseaeridge", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgsearidge, width = input$widthgsearidge)
    })
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("bubbleplot_gsea_ridge.pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("bubbleplot_gsea_ridge.jpeg",sep=""),width=input$widthgsearidge,height=input$heightgsearidge)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("bubbleplot_gsea_ridge.bmp",sep=""),width=input$widthgsearidge,height=input$heightgsearidge)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("bubbleplot_gsea_ridge.tiff",sep=""),width=input$widthgsearidge,height=input$heightgsearidge)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    print(pl)
  }
  )
  observeEvent(input$actionButtomRunningScore,{
    gsea<-gsea_results()[[input$selectgsea]]
    runningscore_plot<-list()
    names_running_score(strsplit(input$NameRunningPlot,",")[[1]])
    if(input$NameRunningPlot=="")stop()
    for(i in 1:length(strsplit(input$NameRunningPlot,",")[[1]])){
      id<-strsplit(input$NameRunningPlot,",")[[1]][i]
      if(input$addrunningscoreplotgsea){
        runningscore_plot[[i]]<-eval(parse(text=input$addrunningscoreplotgseatext))
      }
      else{
        w<-which(gsea_results()[[input$selectgsea]]@result$ID==id)
        if(length(w)==0){
          w<-which(gsea_results()[[input$selectgsea]]@result$ID==substring(id,1,nchar(id)-1))
          id<-substring(id,1,nchar(id)-1)
        }
        if(length(w)==0){
          next
        }
        else{
          runningscore_plot[[i]]<-gseaplot2(gsea,geneSetID = names(gsea@geneSets)[which(names(gsea@geneSets)==c(rownames(gsea@result)[which(gsea_results()[[input$selectgsea]]@result$ID==id)]))],title=gsea@result$Description[which(gsea_results()[[input$selectgsea]]@result$ID==id)])
        }
      }
    }
    if(length(runningscore_plot)==0){
      showModal(modalDialog(
        title = "No correct pathway name found.",
        "Please copy the name from the 'ID' column. and try again.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      removeNotification(id)
      return(NULL)
    }
    output$runningscoreplotGSEA <- renderUI({
      tagList(
        lapply(seq_along(runningscore_plot), function(i) {
          plotOutput(paste0("plotgseaerunningscore", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(runningscore_plot), function(i) {
      output[[paste0("plotgseaerunningscore", i)]] <- renderPlot({
        runningscore_plot[[i]]
      }, height = input$heightgsearunningscore, width = input$widthgsearunningscore)
    })
    runningscore_plot_gsea_r(runningscore_plot)
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      for(i in 1:length(runningscore_plot)){
        id<-strsplit(input$NameRunningPlot,",")[[1]][i]
        if(input$TypePlotSave=="pdf"){
          pdf(paste("gsea_runningscore_",sub(":","_",id),".pdf",sep=""))
          print(runningscore_plot[[i]])
          dev.off()
        }
        if(input$TypePlotSave=="jpeg"){
          jpeg(paste("gsea_runningscore_",sub(":","_",id),".jpeg",sep=""),width=input$widthgsearunningscore,height=input$heightgsearunningscore)
          print(runningscore_plot[[i]])
          dev.off()
        }
        if(input$TypePlotSave=="bmp"){
          bmp(paste("gsea_runningscore_",sub(":","_",id),".bmp",sep=""),width=input$widthgsearunningscore,height=input$heightgsearunningscore)
          print(runningscore_plot[[i]])
          dev.off()
        }
        if(input$TypePlotSave=="tiff"){
          tiff(paste("gsea_runningscore",sub(":","_",id),".tiff",sep=""),width=input$widthgsearunningscore,height=input$heightgsearunningscore)
          print(runningscore_plot[[i]])
          dev.off()
        }
      }
      setwd(oldwd)
    }
  })
  observeEvent(input$actionButtom35,{
    gsea_plot<-gsea_results()[[input$selectgsea]]
    if(metadata()$GSEA$complete$database[which(metadata()$GSEA$complete$name==input$selectgsea)]=="bader"){
      gsea_plot <- enrichDF2enrichResult(enrichDF=gsea_plot@result, geneColname = "core_enrichment")
    }
    pl<-upsetplot(gsea_plot,n = input$showcategoriesupset)+  theme(
      axis.text.y = element_text(size=10),  # Increase right margin of y-axis title
      plot.margin = margin(t = 10, r = 10, b = 10, l = 200)   # Increase left margin of the entire plot
    )
    
    pl_list<-list()
    pl_list[[1]]<-pl
    plotdata<-plotdata()
    plotdata[["gsea"]][[input$selectgsea]][["upset_plot"]]<-pl
    plotdata(plotdata)
    upsetplotGSEA_r(pl)
    output$upsetplotGSEA <- renderUI({
      tagList(
        lapply(seq_along(pl_list), function(i) {
          plotOutput(paste0("plotgseaeupset", i),height = "100%", width = "100%")
        })
      )
    })
    lapply(seq_along(pl_list), function(i) {
      output[[paste0("plotgseaeupset", i)]] <- renderPlot({
        pl_list[[i]]
      }, height = input$heightgseaupset, width = input$widthgseaupset)
    })
    if(input$autosave){
      oldwd<-getwd()
      if(!dir.exists(paste(input$SavePlotPath,Sys.Date(),sep="/"))){
        dir.create(paste(input$SavePlotPath,Sys.Date(),sep="/"),recursive = T)
      }
      setwd(paste(input$SavePlotPath,Sys.Date(),sep="/"))
      if(input$TypePlotSave=="pdf"){
        pdf(paste("bubbleplot_gsea_upset.pdf",sep=""))
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="jpeg"){
        jpeg(paste("bubbleplot_gsea_upset.jpeg",sep=""),width=input$widthgseaupset,height=input$heightgseaupset)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="bmp"){
        bmp(paste("bubbleplot_gsea_upset.bmp",sep=""),width=input$widthgseaupset,height=input$heightgseaupset)
        print(pl)
        dev.off()
      }
      if(input$TypePlotSave=="tiff"){
        tiff(paste("bubbleplot_gsea_upset.tiff",sep=""),width=input$widthgseaupset,height=input$heightgseaupset)
        print(pl)
        dev.off()
      }
      setwd(oldwd)
    }
    print(pl)
  }
  )
  output$upsetplotGSEA<-renderPlot({
    upsetplotGSEA_r()
  })
  output$downloadDataenrichPath <-downloadHandler(
    filename = function() {
      paste("Pathway_enrichment_analysis","xlsx", sep=".")
    },
    content = function(file) {
      write.xlsx(or_results()[[input$enrichedpathwayobj]]@result, file)
    }
  )
  output$downloadDataenrichPathGSEA <-downloadHandler(
    filename = function() {
      paste("GSEA_analysis","xlsx", sep=".")
    },
    content = function(file) {
      write.xlsx(PathwayEnrich_analysis_down(), file)
    }
  )
  
  output$downloadDataenrichPathGOAT <-downloadHandler(
    filename = function() {
      paste("GOAT_analysis","xlsx", sep=".")
    },
    content = function(file) {
      write.xlsx(PathwayEnrich_analysis_down_goat(), file)
    }
  )
  output$downloadDataenrichPathssgsea <-downloadHandler(
    filename = function() {
      paste("ssgsea_analysis","xlsx", sep=".")
    },
    content = function(file) {
      write.xlsx(as.data.frame(topTable(ssgsea_results()[[input$selectssgsea]], coef=2, n=Inf)), file)
    }
  )
  observeEvent(input$SelectedGene1, {
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$gene_column<-input$SelectedGene1
      metadata(metadata)
    }
  })
  observeEvent(input$Species, {
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$species<-input$Species
      metadata(metadata)
    }
  })
  observeEvent(input$gene_id_name, {
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$gene_type<-input$gene_id_name
      metadata(metadata)
    }
  })
  observeEvent(input$SelectedColumn, {
     if(!is.null(actual_data_set_name())){
          metadata<-metadata()
          metadata[["raw_data"]][[actual_data_set_name()]]$upload$first_sample_column<-input$SelectedColumn
          if(!is.null(input$SelectedColumn)&!is.null(input$SelectedColumnLast)){
            cn<-colnames(raw_data()[[actual_data_set_name()]])
            if(input$SelectedColumn %in% cn & input$SelectedColumnLast%in%cn){
            metadata[["raw_data"]][[actual_data_set_name()]]$upload$samples<-paste(cn[which(cn==input$SelectedColumn):which(cn==input$SelectedColumnLast)],collapse=",")
            }
          }
          metadata(metadata)
     }
  })
  observeEvent(input$SelectedColumnLast, {
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$last_sample_column<-input$SelectedColumnLast
      if(!is.null(input$SelectedColumn)&!is.null(input$SelectedColumnLast)){
        cn<-colnames(raw_data()[[actual_data_set_name()]])
        if(input$SelectedColumn %in% cn & input$SelectedColumnLast%in%cn){
        metadata[["raw_data"]][[actual_data_set_name()]]$upload$samples<-paste(cn[which(cn==input$SelectedColumn):which(cn==input$SelectedColumnLast)],collapse=",")
        }
      }
      metadata(metadata)
    }
  })
  observe({
    req(input$txtTreatment)
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$treatment<-input$txtTreatment
      metadata(metadata)
    }
  })
  observe({
    req(input$private_computer)
    req(https()[["http_proxy"]])
    if(input$private_computer!="UKD"){
      erg<-try(curl::has_internet())
      if(any(class(erg)=="try-error") | erg==F){
        Sys.setenv("HTTP_PROXY" = https()$http_proxy)
        Sys.setenv("HTTPS_PROXY" = https()$https_proxy)
        erg<-try(curl::has_internet())
        if(any(class(erg)=="try-error")){
          Sys.unsetenv("HTTPS_PROXY")
          Sys.unsetenv("HTTP_PROXY")
        }
      }
    }
    else{
      Sys.setenv("HTTP_PROXY" = "10.1.200.1:8080")
      Sys.setenv("HTTPS_PROXY" = "10.1.200.1:8080")
    }
    
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$treatment<-input$txtTreatment
      metadata(metadata)
    }
  })
  observe({
    req(input$txtBatch)
    if(!is.null(actual_data_set_name())){
      metadata<-metadata()
      metadata[["raw_data"]][[actual_data_set_name()]]$upload$batch<-input$txtBatch
      metadata(metadata)
    }
  })
  observeEvent(input$changedebugmode,{
    browser()
  })
  
  observeEvent(input$testInternet,{
    test_internet<-curl::has_internet()
    if(test_internet){
    showModal(modalDialog(
      title = "Internet connection.",
      "Great, R is able to connect to the internet.",
      easyClose = TRUE,
      footer = modalButton("Close")
    ))
    }
    else{
      showModal(modalDialog(
        title = "No internet connection.",
        "R is not able to connect to the internet.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
    }
  })
  observeEvent(input$update_btn2,{
    if(is.null(input$file2$datapath)){
      showModal(modalDialog(
        title = "No older session loaded.",
        "Please first define the older session via the button on the right.",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    L<-readRDS(input$file2$datapath)
    for(i in names(L)){
      eval(parse(text=paste(i,"(L[[i]])",sep="")))
    }
  })
  observeEvent(input$getTimeButton, {
    currentTime <- Sys.time()
    output$currentTime <- renderText({
      paste("Current time:", format(currentTime, "%Y-%m-%d %H:%M:%S"))
    })
  })
  observeEvent(input$actionButtonssgsea,{
    id<-showNotification(paste("Run ssgsea analysis"),closeButton=FALSE)
    # Show modal dialog
    if(any(names(ssgsea_results())==input$ssgsea_name)){
    showModal(modalDialog(
      title = "Error: name already assigned",
      "There is already a ssgsea result with the provided name. Please correct it before proceeding.",
      easyClose = TRUE,
      footer = modalButton("Close")
    ))
    removeNotification(id)
    # Exit the function to stop further execution
    return(NULL)
    }
    mdata<-metadata()
    raw_dataset<-mdata$datasets[[input$ssgsea_database]]$parameter$original.dataset
    raw_dataset<-mdata$datasets[[input$ssgsea_database]]$parameter[["original.dataset"]]
    gt<-mdata$raw_data[[raw_dataset]]$upload$gene_type
    if(class(data_results()[[input$ssgsea_database]])=="DESeqDataSet" & metadata()$datasets[[input$ssgsea_database]]$parameter$batch.adjusted ){
      counts<-as.data.frame(cbind(rownames(data_results()[[input$ssgsea]]),edgeR:::cpm(batch_adj_data()[[input$ssgsea]], log = T)))
    }
    else{
      counts<-as.data.frame(cbind(data_results()[[input$ssgsea_database]]$gene,edgeR:::cpm(data_results()[[input$ssgsea_database]], log = T)))
    }
    if(input$ssgseaDatabase=="Wiki"){
      wiki_gene_sets <- msigdbr(species = ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Human","Homo sapiens",ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse","Mus musculus",NA)), category = "C2", subcategory = "CP:WIKIPATHWAYS")
      gene_sets_list <- split(wiki_gene_sets[,ifelse(gt=="SYMBOL","gene_symbol",paste(tolower(gt),"gene",sep="_"))], wiki_gene_sets$gs_name)
    }
    if(input$ssgseaDatabase=="Kegg"){
      kegg_gene_sets <- msigdbr(species =ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Human","Homo sapiens",ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse","Mus musculus",NA)), category = "C2", subcategory = "CP:KEGG")
      gene_sets_list <- split(kegg_gene_sets[,ifelse(gt=="SYMBOL","gene_symbol",paste(tolower(gt),"gene",sep="_"))], kegg_gene_sets$gs_name)
    }
    if(input$ssgseaDatabase=="GO"){
      go_bp_gene_sets <- msigdbr(species =ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Human","Homo sapiens",ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse","Mus musculus",NA)), category = "C5")
      gene_sets_list <- split(go_bp_gene_sets[,ifelse(gt=="SYMBOL","gene_symbol",paste(tolower(gt),"gene",sep="_"))], go_bp_gene_sets$gs_exact_source)
    }
    if(input$ssgseaDatabase=="Reactome"){
      reactome_gene_sets <- msigdbr(species = ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Human","Homo sapiens",ifelse(mdata$raw_data[[raw_dataset]]$upload$species=="Mouse","Mus musculus",NA)), category = "C2", subcategory = "CP:REACTOME")
      gene_sets_list <- split(reactome_gene_sets[,ifelse(gt=="SYMBOL","gene_symbol",paste(tolower(gt),"gene",sep="_"))], reactome_gene_sets$gs_name)

    }
    ngs<-names(gene_sets_list)
    gene_sets_list<-lapply(names(gene_sets_list),function(z){
      as.data.frame(gene_sets_list[[z]])[,1]
    })
    names(gene_sets_list)<-ngs
    rownames(counts)<-counts[,1]
    if(input$ssgsea_method=="gsva"){
      gsvaPar <- gsvaParam(as.matrix(counts[,-1]), gene_sets_list,minSize = input$minGSSizessgsea,maxSize = input$maxGSSizessgsea,kcdf = "Gaussian")
    }
    else{
      gsvaPar <- ssgseaParam(as.matrix(counts[,-1]), gene_sets_list,minSize = input$minGSSizessgsea,maxSize = input$maxGSSizessgsea)
    }
    sgsea_res<-gsva(gsvaPar)
    
    mod <- model.matrix(~ factor(unlist(strsplit(mdata$raw_data$raw_dataset$upload$treatment,","))))
    colnames(mod)[1] <- c("Intercept")
    fit <- lmFit(as.matrix(sgsea_res), mod)
    fit <- eBayes(fit)
    sgsea<-ssgsea()
    sgsea_fit<-ssgsea_results()
    if(is.null(sgsea[[input$ssgsea_name]])){
      sgsea[[input$ssgsea_name]]<-sgsea_res
      sgsea_fit[[input$ssgsea_name]]<-fit
    }
    ssgsea(sgsea)
    ssgsea_results(sgsea_fit)
    if(is.null(mdata[["ssgsea"]][["complete"]])){
      mdata[["ssgsea"]][["complete"]]<-data.frame("name"=input$ssgsea_name,"normalized_data"=input$ssgsea_database,"database"=input$ssgseaDatabase,"minGSSize" = input$minGSSizessgsea,"maxGSSize" = input$maxGSSizessgsea)
    }
    else{
      if(length(w<-which(mdata[["ssgsea"]][["complete"]]$name==input$ssgsea_name))==0){
        mdata[["ssgsea"]][["complete"]]<-rbind(mdata[["ssgsea"]][["complete"]],data.frame("name"=input$ssgsea_name,"normalized_data"=input$ssgsea_database,"database"=input$ssgseaDatabase,"minGSSize" = input$minGSSizessgsea,"maxGSSize" = input$maxGSSizessgsea))
      }
    } 
    norm_dataset<-input$ssgsea_database
    raw_dataset<-mdata$datasets[[norm_dataset]]$parameter[["original.dataset"]]
    if(is.null(mdata[["raw_data"]][[raw_dataset]][["ssgsea"]])){
      mdata[["raw_data"]][[raw_dataset]][["ssgsea"]]<-data.frame("ssgsea_name"=input$ssgsea_name)
    }
    else{
      mdata[["raw_data"]][[raw_dataset]][["ssgsea"]]<-rbind(mdata[["raw_data"]][[raw_dataset]][["ssgsea"]],
                                                             data.frame("ssgsea_name"=input$ssgsea_name))
      
    }
    metadata(mdata)
    removeNotification(id)
  })
  output$downloadDataButtom <-downloadHandler(
    filename = function() {
      paste("normalized_log_cpm","xlsx", sep=".")
    },
    content = function(file) {
      if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" & metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted ){
        write.xlsx(as.data.frame(cbind(rownames(data_results()[[input$histnormdata]]),edgeR:::cpm(batch_adj_data()[[input$histnormdata]], log = T))),file)
      }
      else{
        write.xlsx(as.data.frame(cbind(data_results()[[input$histnormdata]]$gene,edgeR:::cpm(data_results()[[input$histnormdata]], log = T))),file)
      }
    }
  )
  output$downloadDataButtom2 <-downloadHandler(
    filename = function() {
      paste("normalized_counts","xlsx", sep=".")
    },
    content = function(file) {
      if(input$tableshow=='normalized'){
        if(class(data_results()[[input$histnormdata]])=="DESeqDataSet" & metadata()$datasets[[input$histnormdata]]$parameter$batch.adjusted ){
          write.xlsx(as.data.frame(cbind(rownames(data_results()[[input$histnormdata]]),batch_adj_data()[[input$histnormdata]])),file)
        }
        else if(class(data_results()[[input$histnormdata]])=="DESeqDataSet"){
          write.xlsx(as.data.frame(cbind(rownames(assays(data_results()[[input$histnormdata]])[[1]]),assays(data_results()[[input$histnormdata]])[[1]][[input$histnormdata]])),file)
        }
        else{
          write.xlsx(as.data.frame(cbind(data_results()[[input$histnormdata]]$gene,data_results()[[input$histnormdata]]$counts)),file)
        }
      }
    }
  )
  output$downloadDataButtom3 <-downloadHandler(
    filename = function() {
      paste("raw_counts","xlsx", sep=".")
    },
    content = function(file) {
      w1<-which(colnames(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]])==metadata()[["raw_data"]][[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]]$upload$first_sample_column)
      w2<-which(colnames(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]])==metadata()[["raw_data"]][[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]]$upload$last_sample_column)
      w3<-which(colnames(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]])==metadata()[["raw_data"]][[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]]$upload$gene_column)
      write.xlsx(as.data.frame(raw_data()[[metadata()$datasets[[input$histnormdata]]$parameter$original.dataset]][,c(w3,w1:w2)]),file)
    }
  )
  output$downloadTopTag <-downloadHandler(
    filename = function() {
      paste("DEG_analysis","xlsx", sep=".")
    },
    content = function(file) {
      tT<-tTag_all()
      write.xlsx(tT, file)
    }
  )
  
  output$downloadTF <-downloadHandler(
    filename = function() {
      paste("TF_result","xlsx", sep=".")
    },
    content = function(file) {
      tT<-TF_results()[[input$chooseTFResult]]
      write.xlsx(tT, file)
    }
  )
  observeEvent(input$saveBookmark, {
    id<-showNotification(paste("Save shiny session"),closeButton=FALSE)
    if(substring(input$bookmarksavepath,nchar(input$bookmarksavepath))!="/"){
      bookmarksavepath<-paste(input$bookmarksavepath,"/",sep="")
    }
    oldwd<-getwd()
    # Save the bookmark object to a specific file path
    if (!dir.exists(bookmarksavepath)) {
      dir.create(bookmarksavepath, recursive = TRUE)
      cat("Folder created at", bookmarksavepath, "\n")
    }
    setwd(bookmarksavepath)
    input<-reactiveValuesToList(input)
    if(input$reload){
      file.copy(from=paste(input$reloadpath,"0.tabular",sep="/"),to=getwd())
    }
    else{
      file.copy(from=input$file1$datapath,to=getwd())
    }
    base::saveRDS(input, file = "input.rds")
    reactiveValList<-list("names_running_score"=names_running_score(),"BubblePlotGSEA_r"=BubblePlotGSEA_r(),
                          "netmapGSEA_r"=netmapGSEA_r(),"ridgeplotGSEA_r"=ridgeplotGSEA_r(),
                          "upsetplotGSEA_r"=upsetplotGSEA_r(),"gsea_plot_r"=gsea_plot_r(),
                          "enrichmentmapGSEA_r"=enrichmentmapGSEA_r(),"BubblePlot_r"=BubblePlot_r(),
                          "volcano_pl_r"=volcano_pl_r(),"heatmap_pl_r"=heatmap_pl_r(),"volcano_nr"=volcano_nr(),
                          "heatmap_nr"=heatmap_nr(),"bubbleplot_nr"=bubbleplot_nr(),"bubbleplotgsea_nr"=bubbleplotgsea_nr(),
                          "bubbleplotgsea_nr"=bubbleplotgsea_nr(),"barplot_gene_names"=barplot_gene_names(),
                          "actual_group_ordering"=actual_group_ordering(),
                          "runningscore_plot_gsea_r"=runningscore_plot_gsea_r(),"EnrichmentAnalysis_r"=EnrichmentAnalysis_r(),
                          "first_calc"=first_calc(),"first_calc_raw"=first_calc_raw(),"data_set_loaded"=data_set_loaded(),
                          "Design_r"=Design_r(),"gene_list"=gene_list(),"term_2_gene"=term_2_gene(),
                          "tTag_new"=tTag_new(),"tTag_all"=tTag_all())
    base::saveRDS(reactiveValList,file="reactiveValList.rds")
    complete_data<-list("raw_data"=raw_data(),"deg_results"=degdata(),"gsea_results"=gsea_results(),"goat_results"=goat_results(),"normalized_data_value"=data_results(),
                        "metadata"=metadata(),"or_results"=or_results(),"visse_results"=visse_results(),"normalized_data"=design_results(),
                        "ssgsea"=ssgsea_results(),"sgsea"=ssgsea())
    base::saveRDS(complete_data,file="complete_data_2.rds")
    setwd(oldwd)
    removeNotification(id)
  })
  observeEvent(input$update_btn, {
    erg<-try(setwd(input$reloadpath))
    if(class(erg)=="try-error"){
      showModal(modalDialog(
        title = "No correct path provided.",
        "The provided path does not exist. Please use another one",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    else{
      if("bulk_app_report.Rmd"%in%list.files()){
          showModal(modalDialog(
            title = "Correct path provided.",
            "The provided path exists and contains the report.",
            easyClose = TRUE,
            footer = modalButton("Close")
          ))
          return(NULL)
      }
      else{
        showModal(modalDialog(
          title = "The file bulk_app_report.Rmd is missing.",
          "Please get the file from 'https://github.com/FillaTim/RNA-Seq-App/tree/Code.'",
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
        return(NULL)
      }
    }
  })
  # Update the query string
  
  writeLines(con = "report.Rmd", text = "---
title: 'RNA Sequencing Report'
author: 'Tim Filla'
date: '`r Sys.Date()`'
output: 
  html_document:
    toc: true
    toc_float: true
    df_print: paged
params:
  sessioninfo: NA
  plotly_object: NA
  test: NA
  plot_bcv: NA
  plot_volcano: NA
  plot_heatmap: NA
  n_volcano_plot: NA
  toptn: NA
  pval_bord: NA
  fc_border: NA
  plot_bubble: NA
  species: NA
  enrich_method: NA
  treatment_spec: NA
  tab_batch: NA
  norm_method: NA
  bcv_plot: NA
  QLDisp_Plot: NA
  dim_red_plot: NA
  plot_bubble_gsea: NA
  dim_red_plot1: NA
  dim_red_plot2: NA
  batchyesno: NA
  norm_plot: NA
  emapplot: NA
  cnetplot: NA
  ridgeplot: NA
  upsetplot: NA
  runningscoreplot: NA
---

# RNA Sequencing Analysis

**Species**: `r params$species`

**Normalization method**: `r params$norm_method`

**Enrichment analysis method**: `r params$enrich_method`

**Treatment specification**: `r params$treatment_spec`

```{r create batchtab, echo=FALSE, message=FALSE, results='hide'}
if(params$batchyesno){
  tab_batch<-params$tab_batch
}
if(!params$batchyesno){
  tab_batch<-c('no batch effect specified')
}
```

**Batch specification**: `r tab_batch`

## Data check

### normalisation plot

```{r normplot, echo=FALSE, message=FALSE, out.width='100%'}
print(params$norm_plot)
```

### BCV Plot

```{r BCVplot, echo=FALSE, message=FALSE, out.width='100%'}
plotBCV(params$bcv_plot)
```

### Dimension reduction Plot

```{r dimredplot, echo=FALSE, message=FALSE, out.width='100%'}
if(params$batchyesno){
  print(params$dim_red_plot1)
  print(params$dim_red_plot2)
}
if(!params$batchyesno){
  params$dim_red_plot
}
```

## Differential expression analysis

### QLDisp Plot

```{r QLDispplot, echo=FALSE, message=FALSE, out.width='100%'}
plotQLDisp(params$QLDisp_Plot)
```

Thresholds for differential analysis are BH-adjusted p-value < `r params$pval_bord` and fold change > `r 2^params$fc_border`.

### Volcano plot

After cutoff, `r sum(params$toptn == 'Up')` genes are upregulated, `r sum(params$toptn == 'Down')` genes are downregulated, and `r sum(params$toptn == 'Non-DE')` genes do not pass the statistical thresholds.

Volcano plot with top `r params$n_volcano_plot` deregulated genes annotated:

```{r volcano_plot, echo=FALSE, message=FALSE, out.width='100%'}
params$plot_volcano
```

### Heatmap plot

```{r heatmap, echo=FALSE, message=FALSE, out.width='100%'}
params$plot_heatmap
```


## Pathway analysis

### Over-representation analysis

#### GOBP over-representation analysis


```{r bubbleplot, echo=FALSE, message=FALSE, out.width='100%'}
params$plot_bubble
```

### GSEA analysis

```{r bubbleplotGSEA, echo=FALSE, message=FALSE, out.width='100%'}
params$plot_bubble_gsea
```

```{r ridgeplotGSEA, echo=FALSE, message=FALSE, out.width='100%'}
params$ridgeplot
```

```{r upsetplotGSEA, echo=FALSE, message=FALSE, out.width='100%'}
params$upsetplot
```

```{r emapplotGSEA, echo=FALSE, message=FALSE, out.width='100%'}
params$emapplot
```

```{r cnetplotGSEA, echo=FALSE, message=FALSE, out.width='100%'}
params$cnetplot
```

```{r runningscoreplotGSEA, echo=FALSE, message=FALSE, out.width='100%'}
for(i in 1:length(params$runningscoreplot)){
print(params$runningscoreplot[[i]])
}

```

## Session informations


```{r sessionInformation, echo=FALSE, message=FALSE, out.width='100%'}
pander(sessionInfo())
```
           "

  )
  observeEvent(input$generate_report,{
    tmp_file<-getwd()
    if(!"bulk_app_report.Rmd"%in%list.files()){
      showModal(modalDialog(
        title = "The file bulk_app_report.Rmd is missing.",
        "Please get the file from 'https://github.com/FillaTim/RNA-Seq-App/tree/Code.'",
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
      return(NULL)
    }
    complete_data<-list("deg_results"=degdata(),"gsea_results"=gsea_results(),"goat_results"=goat_results(),"normalized_data_value"=data_results(),
                        "metadata"=metadata(),"raw_data"=raw_data(),"visse_results"=visse_results(),"normalized_data"=design_results(),
                        "or_results"=or_results(),"plot_data"=plotdata(),"batch_adjusted_data"=batch_adj_data(),
                        "ssgsea"=ssgsea_results(),"sgsea"=ssgsea(),"TF_results"=list("values"=TF_results(),"statistics"=TF_statistic_results()))
    timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")  # Format: YYYYMMDD_HHMMSS
    output_file <- paste0("report_", timestamp, ".html")
    setwd(input$reloadpath)
    if(input$savefilereport){
      erg<-try(base::saveRDS(complete_data,file=paste("complete_data_",timestamp,".rds",sep="")))
      if(any(class(erg)=="try-error")){
        showModal(modalDialog(
          title = "Failed to save data used for report generation.",
          paste("Failed with error, but continue with report generation:",erg[1]),
          easyClose = TRUE,
          footer = modalButton("Close")
        ))
      }
    }
    if(input$savesession){
      L<-list("ssgsea"=ssgsea(),"ssgsea_results=ssgsea_results()",
              "TF_results"=TF_results(),
              "TF_statistic_results"=TF_statistic_results(),
              "names_running_score"=names_running_score(),
              "BubblePlotGSEA_r"= BubblePlotGSEA_r(),
              "netmapGSEA_r"= netmapGSEA_r(),
              "actual_data_set"=actual_data_set(),
              "actual_data_set_name"=actual_data_set_name(),
              "batch_adj_data"=batch_adj_data(),
              "ridgeplotGSEA_r"= ridgeplotGSEA_r(),
              "upsetplotGSEA_r"= upsetplotGSEA_r(),
              "gsea_plot_r"= gsea_plot_r(),
              "enrichmentmapGSEA_r"= enrichmentmapGSEA_r(),
              "gsea_results"=gsea_results(),
              "plotdata"=plotdata(),
              "visse_results"=visse_results(),
              "goat_results"=goat_results(),
              "genelist_results"=genelist_results(),
              "deg_results"=deg_results(),
              "deg_results_filtered"=deg_results_filtered(),
              "or_results"=or_results(),
              "data_results"=data_results(),
              "raw_data"=raw_data(),
              "batch_adjusted_data"=batch_adjusted_data(),
              "design_results"=design_results(),
              "metadata "= metadata(),
              "degdata "= degdata(),
              "BubblePlot_r"= BubblePlot_r(),
              "volcano_pl_r"= volcano_pl_r(),
              "heatmap_pl_r"=heatmap_pl_r(),
              "heatmap_pl_r2"=heatmap_pl_r2(),
              "volcano_nr"=volcano_nr(),
              "heatmap_nr"=heatmap_nr(),
              "bubbleplotgsea_nr"=bubbleplotgsea_nr(),
              "barplot_gene_names"=barplot_gene_names(),
              "name_heatmap_2"=name_heatmap_2(),
              "actual_group_ordering"=actual_group_ordering(),
              "actual_group_ordering2"=actual_group_ordering2(),
              "runningscore_plot_gsea_r"=runningscore_plot_gsea_r(),
              "EnrichmentAnalysis_r"=EnrichmentAnalysis_r(),
              "first_calc"=first_calc(),
              "first_calc_raw"=first_calc_raw(),
              "data_set_loaded"=data_set_loaded(),
              "Design_r"=Design_r(),
              "gene_list"=gene_list(),
              "term_2_gene"=term_2_gene(),
              "barplot_genes"=barplot_genes(),
              "tTag_new"=tTag_new(),
              "tTag_all"=tTag_all(),
              "glmQLFTestfit_l"=glmQLFTestfit_l())
      erg<-try(base::saveRDS(L,file=paste("saved_file_",timestamp,".rds",sep="")),silent=T)
      if(any(class(erg)=="try-error")){
        erg2<-base::saveRDS(L,file="saved_file.rds")
        if(any(class(erg)=="try-error") &any(class(erg2)=="try-error")){
          showModal(modalDialog(
            title = "Failed to save session.",
            paste("Failed with error, but continue with report generation:",erg[1]),
            easyClose = TRUE,
            footer = modalButton("Close")
          ))
        }
        if(any(class(erg)=="try-error") &!any(class(erg2)=="try-error")){
          showModal(modalDialog(
            title = "Session saved.",
            paste("Session saved without timestamp."),
            easyClose = TRUE,
            footer = modalButton("Close")
          ))
        }
      }
    }
    erg<-try(rmarkdown::render("bulk_app_report.Rmd", params = list(complete_data=complete_data),output_file = output_file))
    if(any(class(erg)=="try-error")){
      showModal(modalDialog(
        title = "Failed to generate report.",
        paste("Failed with error:",erg[1]),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
    }
    else{
      showModal(modalDialog(
        title = "Report succesfully generated.",
        paste("The report was generated and is saved as", output_file,"at location",getwd(),sep=" "),
        easyClose = TRUE,
        footer = modalButton("Close")
      ))
    }
  })
  output$report_button <- downloadHandler(
    filename = "report.html",
    content = function(file) {
      tempReport <- tempfile(fileext = ".Rmd") # make sure to avoid conflicts with other shiny sessions if more params are used
      print(getwd())
      file.copy("report.Rmd", tempReport, overwrite = TRUE)
      rmarkdown::render(tempReport, output_format = "html_document", output_file = file, output_options = list(self_contained = TRUE),
                        params = list(plot_volcano=try(volcano_pl_r()),plot_heatmap=try(heatmap_pl_r()),n_volcano_plot=input$NumberTopGeneVolcano,
                                      toptn=RmdTopT()$DEG,pval_bord=input$pvaluelogFC,fc_border=log2(input$log2valueTopTag),
                                      plot_bubble = try(BubblePlot_r()),species=input$Species,
                                      enrich_method=input$EnrichmentMethod,
                                      tab_batch= try(BatchTabKnitr(),silent=TRUE),
                                      treatment_spec=TreatmentTabKnitr(),
                                      norm_method=input$normMethod,
                                      bcv_plot=first_calc(),
                                      QLDisp_Plot= fit_r(),
                                      sessioninfo= sessionInfo(),
                                      dim_red_plot=dimredplot_r_n(),
                                      plot_bubble_gsea=try(BubblePlotGSEA_r()),
                                      dim_red_plot1=try(dimredplot_r_1(),silent=TRUE),
                                      dim_red_plot2=try(dimredplot_r_2(),silent=TRUE),
                                      upsetplot=try(upsetplotGSEA_r(),silent=TRUE),
                                      emapplot=try(enrichmentmapGSEA_r(),silent=TRUE),
                                      ridgeplot=try(ridgeplotGSEA_r(),silent=TRUE),
                                      cnetplot=try(netmapGSEA_r(),silent=TRUE),
                                      batchyesno=input$BatchYesNo,
                                      runningscoreplot=try(runningscore_plot_gsea_r(),silent=TRUE),
                                      norm_plot=normal_plot())
      )
    }
  )
  
  output$downloadDataButtomVolcano <-downloadHandler(
    filename =  function() {
      if(input$txtOutputPlot==""){
        "Standard."
      }
      else{
        paste(input$txtOutputPlot,".",sep="")
      }
    },
    content = function(file) {
      if(input$plotDownType=="pdf"){
        pdf(file) # open the pdf device
      }
      if(input$plotDownType=="jpeg"){
        jpeg(file,res=input$plotRes) # open the pdf device
      }
      if(input$plotDownType=="bmp"){
        bmp(file,res=input$plotRes) # open the pdf device
      }
      if(input$plotDownType=="png"){
        png(file,res=input$plotRes) # open the pdf device
      }
      if(input$plotDownType=="tiff"){
        tiff(file,res=input$plotRes) # open the pdf device
      }
      print(pl_fun())
      dev.off()  # turn the device off
      
    } 
  )
}
# Correct batch effects for RNA-seq count data using a negative binomial distribution
# Adjust count towards the reference batch with minimum estimated dispersion

#' @param counts Raw count matrix from genomic studies (dimensions gene x sample) 
#' @param batch Batch covariate (only one batch allowed)
#' @param group Vector / factor for condition of interest 
#' @param covar_mod Model matrix for other covariates to include in linear model besides batch and condition of interest
#' @param full_mod Boolean, if TRUE include condition of interest in model
#' @param gene.subset.n Number of genes to use in empirical Bayes estimation, only useful when shrink = TRUE
#' @param genewise.disp Compute dispersion parameter for each gene = FALSE
#' @return data A probe x sample count matrix, adjusted for batch effects.
#' 
#' @examples 
#' #combatseq_new <- ComBat_ref(counts=cts_sub, batch=batch_sub, group=group_sub, genewise.disp=FALSE)
#' #adj_counts <- ComBat_ref(counts=cts, batch=batch, group=group,  genewise.disp=FALSE)
#' 
#' @export
#' 

ComBat_ref <- function(counts, batch, group=NULL, covar_mod=NULL, full_mod=TRUE, 
                       gene.subset.n=NULL, genewise.disp=FALSE) 
{
  ########  Preparation  ######## 
  counts <- as.matrix(counts)
  
  ## Does not support 1 sample per batch yet
  batch <- as.factor(batch)
  if(any(table(batch)<=1)){
    stop("ComBat-seq doesn't support 1 sample per batch yet")
  }
  
  ## Remove genes with only 0 counts in any batch
  keep_lst <- lapply(levels(batch), function(b){
    which(apply(counts[, batch==b], 1, function(x){!all(x==0)}))
  })
  keep <- Reduce(intersect, keep_lst)
  rm <- setdiff(1:nrow(counts), keep)
  countsOri <- counts
  counts <- counts[keep, ]
  
  # require bioconductor 3.7, edgeR 3.22.1
  dge_obj <- DGEList(counts=counts)
  
  ## Prepare characteristics on batches
  n_batch <- nlevels(batch)  # number of batches
  batches_ind <- lapply(1:n_batch, function(i){which(batch==levels(batch)[i])}) # list of samples in each batch  
  n_batches <- sapply(batches_ind, length)
  #if(any(n_batches==1)){mean_only=TRUE; cat("Note: one batch has only one sample, setting mean.only=TRUE\n")}
  n_sample <- sum(n_batches)
  cat("Found",n_batch,'batches\n')
  
  # disp_common = rep(0, n_batch)
  # for (i in 1:n_batch) {
  #   disp_common[i] <- estimate_Batch_CommonDisp(counts[, batches_ind[[i]]], as.character(group[batches_ind[[i]]]))
  #   cat("Batch ",i, " dispersion = ", disp_common[i], "\n")
  # }
  
  #if(any(n_batches==1)){mean_only=TRUE; cat("Note: one batch has only one sample, setting mean.only=TRUE\n")}
  
  ## Make design matrix 
  # batch, use the first batch as the reference
  batchmod <- model.matrix(~batch)  # colnames: levels(batch)
  # covariate
  group <- as.factor(group)
  n_group <- nlevels(group)      # number of groups
  groups_ind <- lapply(1:n_group, function(i) {which(group==levels(group)[i])})  # list of samples in each group
  n_groups <- sapply(groups_ind, length)
  if(full_mod & nlevels(group)>1){
    cat("Using full model in ComBat-seq.\n")
    mod <- model.matrix(~0+group)  # model.matrix(~0+group)
  }else{
    cat("Using null model in ComBat-seq.\n")
    mod <- model.matrix(~1, data=as.data.frame(t(counts)))
  }
  # combine
  design <- cbind(batchmod, mod)
  ## Check for intercept in covariates, and drop if present
  check <- apply(design, 2, function(x) all(x == 1))
  #if(!is.null(ref)){check[ref]=FALSE} ## except don't throw away the reference batch indicator
  design <- as.matrix(design[,!check])
  ## Check if the design is confounded
  if(qr(design)$rank<ncol(design)){
    #if(ncol(design)<=(n_batch)){stop("Batch variables are redundant! Remove one or more of the batch variables so they are no longer confounded")}
    if(ncol(design)==(n_batch+1)){stop("The covariate is confounded with batch! Remove the covariate and rerun ComBat-Seq")}
    if(ncol(design)>(n_batch+1)){
      if((qr(design[,-c(1:n_batch)])$rank<ncol(design[,-c(1:n_batch)]))){stop('The covariates are confounded! Please remove one or more of the covariates so the design is not confounded')
      }else{stop("At least one covariate is confounded with batch! Please remove confounded covariates and rerun ComBat-Seq")}}
  }
  
  cat("Estimating dispersions\n")
  ## Estimate common dispersion within each batch 
  disp_common <- sapply(1:n_batch, function(i){
    if((n_batches[i] <= ncol(design)-ncol(batchmod)+1) | qr(mod[batches_ind[[i]], ])$rank < ncol(mod)){
      # not enough residual degree of freedom
      return(estimateGLMCommonDisp(counts[, batches_ind[[i]]], design=NULL, subset=nrow(counts)))
    }else{
      return(estimateGLMCommonDisp(counts[, batches_ind[[i]]], design=mod[batches_ind[[i]], ], subset=nrow(counts)))
    }
  })
  for(i in 1:n_batch) {
    cat("Batch ",i, " dispersion = ", disp_common[i], "\n")
  }
  # Choose the batch with the smallest dispersion as the reference batch
  ref_batch = 1
  for (i in 2:n_batch) {
    if (disp_common[i] < disp_common[ref_batch]) {
      ref_batch = i
    }
  }
  cat("Reference batch: ", ref_batch, "\n")
  # Set reference batch as batch 1
  if(ref_batch != 1) {
    # swap disp_common
    tmp <- disp_common[1]
    disp_common[1] <- disp_common[ref_batch]
    disp_common[ref_batch] <- tmp
    for(i in 1:n_sample) {
      if(batch[i] == ref_batch) {
        batch[i] = 1
      } else if (batch[i] == 1) {
        batch[i] = ref_batch
      }
    }
  }
  # re-compute batches_ind
  batches_ind <- lapply(1:n_batch, function(i){which(batch==levels(batch)[i])}) # list of samples in each batch
  n_batches <- sapply(batches_ind, length)
  # Update the design matrix
  batchmod <- model.matrix(~batch)  # colnames: levels(batch)
  # combine
  design <- cbind(batchmod, mod)
  ## Check for intercept in covariates, and drop if present
  check <- apply(design, 2, function(x) all(x == 1))
  #if(!is.null(ref)){check[ref]=FALSE} ## except don't throw away the reference batch indicator
  design <- as.matrix(design[,!check])
  
  if(genewise.disp) {  
    genewise_disp_lst <- lapply(1:n_batch, function(j){
      if((n_batches[j] <= ncol(design)-ncol(batchmod)+1) | qr(mod[batches_ind[[j]], ])$rank < ncol(mod)){
        # not enough residual degrees of freedom - use the common dispersion
        return(rep(disp_common[j], nrow(counts)))
      }else{
        return(estimateGLMTagwiseDisp(counts[, batches_ind[[j]]], design=mod[batches_ind[[j]], ], 
                                      dispersion=disp_common[j], prior.df=0))
      }
    })
  } else {
    genewise_disp_lst <- lapply(1:n_batch, function(j) {
      return(rep(disp_common[j], nrow(counts)))
    }) 
  }
  
  names(genewise_disp_lst) <- paste0('batch', levels(batch))
  ## construct dispersion matrix
  phi_matrix <- matrix(NA, nrow=nrow(counts), ncol=ncol(counts))
  for(k in 1:n_batch){
    phi_matrix[, batches_ind[[k]]] <- vec2mat(genewise_disp_lst[[k]], n_batches[k]) 
  }
  ########  Estimate parameters from NB GLM  ########
  cat("Fitting the GLM model\n")
  glm_f <- glmFit(dge_obj, design=design, dispersion=phi_matrix, prior.count=1e-4)
  
  gamma_hat <- as.matrix(glm_f$coefficients[, 1:(n_batch-1)])
  mu_hat <- glm_f$fitted.values
  phi_hat <- do.call(cbind, genewise_disp_lst)
  
  ########  Adjust the data  ########  
  cat("Adjusting the data\n")
  adjust_counts <- counts
  # adjust batches except for the first one (reference batch)
  for(kk in 2:n_batch) {
    counts_sub <- counts[, batches_ind[[kk]]]
    old_mu <- pmax(mu_hat[, batches_ind[[kk]]], 1e-4)      #numerical stability
    old_phi <- phi_hat[, kk]
    new_mu <- exp(log(old_mu)-vec2mat(gamma_hat[, kk-1], n_batches[kk]))
    # avoid exploding count (mu), new_mu shouldn't increase to more than the ref batch if gamma_hat < 0
    increased_genes = which(gamma_hat[, kk-1] < -0.2)
    ncol = ncol(new_mu)
    ref_max = vec2mat(rowMaxs(mu_hat[, batches_ind[[1]]]), ncol)
    new_mu[increased_genes, ] = pmin(new_mu[increased_genes, ], ref_max[increased_genes, ])
    new_phi <- phi_hat[, 1]
    adjust_counts[, batches_ind[[kk]]] <- match_quantiles(counts_sub=counts_sub,
                                                          old_mu=old_mu, old_phi=old_phi,
                                                          new_mu=new_mu, new_phi=new_phi, keep_zero=FALSE)
  }
  
  ## Add back genes with only 0 counts in any batch (so that dimensions won't change)
  adjust_counts_whole <- matrix(NA, nrow=nrow(countsOri), ncol=ncol(countsOri))
  dimnames(adjust_counts_whole) <- dimnames(countsOri)
  adjust_counts_whole[keep, ] <- adjust_counts
  adjust_counts_whole[rm, ] <- countsOri[rm, ]
  return(adjust_counts_whole)
}

gmt_file_on_http_server <- function(url) {
  response <- GET(url)
  
  if (status_code(response) == 200) {
    content <- httr:::content(x=response, as="text")
    
    # Extract the lines containing file names
    file_lines <- str_extract_all(content, "<a.*?>(.*?)</a>")[[1]]
    
    # Extract the file names from the lines
    file_list <- str_extract(file_lines, "(?<=\\>).+?(?=\\<)")
    
    # Remove empty entries and unwanted files
    file_list <- file_list[file_list != ""]
    file_list <- file_list[!str_detect(file_list, "/")]
    
    # Filter files based on desired pattern
    file_list <- file_list[str_detect(file_list, "GOBP_AllPathways_noPFOCR_no_GO_iea.*symbol.gmt$")]
    
    return(file_list)
  } else {
    cat("Request failed with status code", status_code(response), "\n")
    cat("Reason:", response$reason, "\n")
    return(NULL)
  }
}
gmt_file_on_http_server_entrez <- function(url) {
  response <- GET(url)
  
  if (status_code(response) == 200) {
    content <- httr:::content(x=response, as="text")
    
    # Extract the lines containing file names
    file_lines <- str_extract_all(content, "<a.*?>(.*?)</a>")[[1]]
    
    # Extract the file names from the lines
    file_list <- str_extract(file_lines, "(?<=\\>).+?(?=\\<)")
    
    # Remove empty entries and unwanted files
    file_list <- file_list[file_list != ""]
    file_list <- file_list[!str_detect(file_list, "/")]
    
    # Filter files based on desired pattern
    file_list <- file_list[str_detect(file_list, "GOBP_AllPathways_noPFOCR_no_GO_iea.*entrezgene.gmt$")]
    
    return(file_list)
  } else {
    cat("Request failed with status code", status_code(response), "\n")
    cat("Reason:", response$reason, "\n")
    return(NULL)
  }
}
####  Expand a vector into matrix (columns as the original vector)
vec2mat <- function(vec, n_times){
  return(matrix(rep(vec, n_times), ncol=n_times, byrow=FALSE))
}
####  Monte Carlo integration functions
monte_carlo_int_NB <- function(dat, mu, gamma, phi, gene.subset.n){
  weights <- pos_res <- list()
  for(i in 1:nrow(dat)){
    m <- mu[-i,!is.na(dat[i,])]
    x <- dat[i,!is.na(dat[i,])]
    gamma_sub <- gamma[-i]
    phi_sub <- phi[-i]
    
    # take a subset of genes to do integration - save time
    if(!is.null(gene.subset.n) & is.numeric(gene.subset.n) & length(gene.subset.n)==1){
      if(i==1){cat(sprintf("Using %s random genes for Monte Carlo integration\n", gene.subset.n))}
      mcint_ind <- sample(1:(nrow(dat)-1), gene.subset.n, replace=FALSE)
      m <- m[mcint_ind, ]; gamma_sub <- gamma_sub[mcint_ind]; phi_sub <- phi_sub[mcint_ind]
      G_sub <- gene.subset.n
    }else{
      if(i==1){cat("Using all genes for Monte Carlo integration; the function runs very slow for large number of genes\n")}
      G_sub <- nrow(dat)-1
    }
    
    #LH <- sapply(1:G_sub, function(j){sum(log2(dnbinom(x, mu=m[j,], size=1/phi_sub[j])+1))})  
    LH <- sapply(1:G_sub, function(j){prod(dnbinom(x, mu=m[j,], size=1/phi_sub[j]))})
    LH[is.nan(LH)]=0; 
    if(sum(LH)==0 | is.na(sum(LH))){
      pos_res[[i]] <- c(gamma.star=as.numeric(gamma[i]), phi.star=as.numeric(phi[i]))
    }else{
      pos_res[[i]] <- c(gamma.star=sum(gamma_sub*LH)/sum(LH), phi.star=sum(phi_sub*LH)/sum(LH))
    }
    
    weights[[i]] <- as.matrix(LH/sum(LH))
  }
  pos_res <- do.call(rbind, pos_res)
  weights <- do.call(cbind, weights)
  res <- list(gamma_star=pos_res[, "gamma.star"], phi_star=pos_res[, "phi.star"], weights=weights)	
  return(res)
} 
####  Match quantiles
# keep_zero: zero values in the original counts don't change
match_quantiles <- function(counts_sub, old_mu, old_phi, new_mu, new_phi, keep_zero=TRUE){
  new_counts_sub <- matrix(NA, nrow=nrow(counts_sub), ncol=ncol(counts_sub))
  for(a in 1:nrow(counts_sub)){
    for(b in 1:ncol(counts_sub)){
      if(keep_zero) {
        if(counts_sub[a, b] <= 1){
          new_counts_sub[a,b] <- counts_sub[a, b]
        }else{
          tmp_p <- pnbinom(counts_sub[a, b]-1, mu=old_mu[a, b], size=1/old_phi[a])
          if(abs(tmp_p-1)<1e-4){
            new_counts_sub[a,b] <- counts_sub[a, b]  
            # for outlier count, if p==1, will return Inf values -> use original count instead
          }else{
            new_counts_sub[a,b] <- 1+qnbinom(tmp_p, mu=new_mu[a, b], size=1/new_phi[a])
          }
        }
      } else {
        tmp_p = pnbinom(counts_sub[a, b], mu=old_mu[a, b], size=1/old_phi[a])
        
        if(abs(tmp_p-1) < 1e-6) {
          new_counts_sub[a,b] <- counts_sub[a, b]  
          # for outlier count, if p==1, will return Inf values -> use original count instead
        } else {
          new_counts_sub[a,b] <- qnbinom(tmp_p, mu=new_mu[a, b], size=1/new_phi[a])
        }
      }
    }
  }
  return(new_counts_sub)
}
mapDisp <- function(old_mu, new_mu, old_phi, divider){
  new_phi <- matrix(NA, nrow=nrow(old_mu), ncol=ncol(old_mu))
  for(a in 1:nrow(old_mu)){
    for(b in 1:ncol(old_mu)){
      old_var <- old_mu[a, b] + old_mu[a, b]^2 * old_phi[a, b]
      new_var <- old_var / (divider[a, b]^2)
      new_phi[a, b] <- (new_var - new_mu[a, b]) / (new_mu[a, b]^2)
    }
  }
  return(new_phi)
}
shinyApp(ui = ui, server = server,enableBookmarking = "server")  
