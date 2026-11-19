library(shiny)
library(ggplot2)

blocks <- read.csv("reports/block-detection.csv")
response <- read.csv("reports/season-response.csv")

ui <- fluidPage(
  titlePanel("Bumblebee visit detection"),
  p("UK PoMS 1 km flower-insect counts, Great Britain, 2017-2022"),
  sidebarLayout(
    sidebarPanel(
      radioButtons("value", "Map value", c("Observed" = "observed", "Held-out prediction" = "prediction")),
      sliderInput("count", "Minimum counts per 100 km block", min = 1, max = max(blocks$n), value = 15),
      p("Each count lasts ten minutes. The results describe visits to the sampled patch of flowers.")
    ),
    mainPanel(
      plotOutput("blocks", height = 480),
      textOutput("coverage"),
      plotOutput("season", height = 280)
    )
  )
)

server <- function(input, output, session) {
  visible_blocks <- reactive(blocks[blocks$n >= input$count, ])
  output$coverage <- renderText(sprintf("%d of %d survey blocks shown.", nrow(visible_blocks()), nrow(blocks)))
  output$blocks <- renderPlot({
    data <- visible_blocks()
    data$measure <- data[[input$value]]
    ggplot(data, aes(block_x, block_y, color = measure, size = n)) +
      geom_point() + coord_equal() + scale_color_viridis_c(limits = c(0, 1)) +
      labs(x = "Easting (km)", y = "Northing (km)", color = "Share", size = "Counts") +
      theme_minimal(base_size = 14)
  })
  output$season <- renderPlot({
    ggplot(response, aes(day, probability)) +
      geom_ribbon(aes(ymin = low, ymax = high), fill = "#87c9ad", alpha = .6) +
      geom_line(color = "#17624f", linewidth = 1) +
      labs(x = "Day of year", y = "Detection probability", title = "Seasonal response at a fixed survey context") +
      theme_minimal(base_size = 14)
  })
}

shinyApp(ui, server)
