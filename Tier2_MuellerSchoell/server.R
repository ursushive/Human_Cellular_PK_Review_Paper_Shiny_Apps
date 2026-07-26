library(ggplot2)
library(shiny)
library(DT)
library(deSolve)


Fun_ODE <- function(t, y, pars) {
   with (as.list(c(y, pars)), {
      dTN <- Vmax1 * CD19 * TN / (KM1 + TN) + kp1 * TN - k12 * TN - ke1 * TN
      dTCM <- Vmax1 * CD19 * TCM / (KM1 + TCM) + kp2 * TCM + k12 * TN - k23 * TCM - ke2 * TCM
      dTEM <- Vmax1 * CD19 * TEM / (KM1 + TEM) + kp3 * TEM + k23 * TCM - k34 * TEM - ke3 * TEM
      dTEff <- k34 * TEM - ke4 * TEff
      dCD19 <- k5 * (1.0 - CD19 / K0) * CD19 - Vmax5_1 * TN * CD19 / (KM5 + CD19) - Vmax5_2 * TCM * CD19 / (KM5 + CD19) - Vmax5_3 * TEM * CD19 / (KM5 + CD19) - Vmax5_4 * TEff * CD19 / (KM5 + CD19)
      return(list(dy = c(dTN, dTCM, dTEM, dTEff, dCD19)))
   })
}


server <- function(input, output, session) {

  observeEvent(input$execute, {

      # Input Parameters
      Vmax1_base_ref <- input$Vmax1_base_ref
      Vmax1_base_low <- input$Vmax1_base_low
      ASCT_Vmax1 <- input$ASCT_Vmax1
      ASCT <- input$ASCT
      CD4_CD8_exp <- input$CD4_CD8_exp
      CD4_CD8_day7 <- input$CD4_CD8_day7
      KM1 <- input$KM1
      kp1 <- input$kp1
      kp2 <- input$kp2
      kp3 <- input$kp3
      k12 <- input$k12
      k23 <- input$k23
      k34 <- input$k34
      ke1 <- input$ke1
      ke2 <- input$ke2
      ke3 <- input$ke3
      ke4 <- input$ke4
      Vmax5_1 <- input$Vmax5_1
      Vmax5_2 <- input$Vmax5_2
      Vmax5_3 <- input$Vmax5_3
      Vmax5_4 <- input$Vmax5_4
      KM5 <- input$KM5
      K0 <- input$K0
      k5 <- input$k5


      # Note in the below, we do not have to pass the variables in global.R.
      Vmax1_ref <- Vmax1_base_ref * (1.0 + ASCT_Vmax1 * ASCT) * (CD4_CD8_day7^CD4_CD8_exp)
      pars <- c(Vmax1 = Vmax1_ref,
                KM1 = KM1,
                kp1 = kp1,
                kp2 = kp2,
                kp3 = kp3,
                k12 = k12,
                k23 = k23,
                k34 = k34,
                ke1 = ke1,
                ke2 = ke2,
                ke3 = ke3,
                ke4 = ke4,
                Vmax5_1 = Vmax5_1,
                Vmax5_2 = Vmax5_2,
                Vmax5_3 = Vmax5_3,
                Vmax5_4 = Vmax5_4,
                KM5 = KM5,
                K0 = K0,
                k5 = k5
	       )


      times <- seq(0, input$T_final, by = input$T_step)

      # Notice the initial conditions are set here.
      y <- c(
             TN = input$TN0,
             TCM = input$TCM0,
             TEM = input$TEM0,
             TEff = input$TEff0,
             CD19 = input$CD190
	    )
      # rtol and atol = 1e-6 is the default accuracy in daspk.
      ODE_ref <- daspk(y = y, times = times, func = Fun_ODE,
		       parms = pars, rtol = 1e-6, atol = 1e-6)
      # Add the TotalCART
      ODE_ref <- cbind(ODE_ref, TotalCART = rowSums(
         ODE_ref[, c("TN", "TCM", "TEM", "TEff"), drop = FALSE]))

      # run it a second time, this time with Vmax1_low.
      Vmax1_low <- Vmax1_base_low * (1.0 + ASCT_Vmax1 * ASCT)
      pars <- c(Vmax1 = Vmax1_low,
                KM1 = KM1,
                kp1 = kp1,
                kp2 = kp2,
                kp3 = kp3,
                k12 = k12,
                k23 = k23,
                k34 = k34,
                ke1 = ke1,
                ke2 = ke2,
                ke3 = ke3,
                ke4 = ke4,
                Vmax5_1 = Vmax5_1,
                Vmax5_2 = Vmax5_2,
                Vmax5_3 = Vmax5_3,
                Vmax5_4 = Vmax5_4,
                KM5 = KM5,
                K0 = K0,
                k5 = k5
	       )
      # Set the initial conditions back to t=0.
      y <- c(
             TN = input$TN0,
             TCM = input$TCM0,
             TEM = input$TEM0,
             TEff = input$TEff0,
             CD19 = input$CD190
	    )
      ODE_low <- daspk(y = y, times = times, func = Fun_ODE,
		       parms = pars, rtol = 1e-6, atol = 1e-6)
      ODE_low <- cbind(ODE_low, TotalCART = rowSums(
         ODE_low[, c("TN", "TCM", "TEM", "TEff"), drop = FALSE]))


      # Confirm that both simulations use identical time points
      stopifnot(isTRUE(all.equal(ODE_ref[, "time"], ODE_low[, "time"])))
      # Give each run's result columns unique names
      ref_values <- ODE_ref[, colnames(ODE_ref) != "time", drop = FALSE]
      low_values <- ODE_low[, colnames(ODE_low) != "time", drop = FALSE]
      colnames(ref_values) <- paste0(colnames(ref_values), "_ref")
      colnames(low_values) <- paste0(colnames(low_values), "_low")
      # Combined result matrix
      ODE <- cbind(time = ODE_ref[, "time"], ref_values, low_values)

      # Retain the deSolve plotting behavior
      class(ODE) <- class(ODE_ref)

      # output$plot <- renderPlot({
         # plot(ODE, xlab = "time", ylab = "conc", type = c("l")) 
      # })

      output$plot <- renderPlot({
        variables <- c("TN", "TCM", "TEM", "TEff", "CD19", "TotalCART")
      
        old_par <- par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
        on.exit(par(old_par))

        for (variable in variables) {
          ref_name <- paste0(variable, "_ref")
          low_name <- paste0(variable, "_low")

          matplot(
            ODE[, "time"],
            ODE[, c(ref_name, low_name), drop = FALSE],
            type = "l",
            lty = 1,
            lwd = 2,
            col = c("blue", "red"),
            xlab = "time",
            ylab = "conc",
            main = variable
          )

          legend(
            "topright",
            legend = c("Reference", "Low"),
            col = c("blue", "red"),
            lty = 1,
            lwd = 2,
            bty = "n",
            cex = 0.8
          )
        }
      }, height = 700)

      output$view <- DT::renderDataTable(ODE, rownames = FALSE)

     output$downloadData <- downloadHandler(
       filename = function() {
          fname <- "output"
          paste(fname, ".csv", sep = "")
       },
       content = function(file){
         write.table(ODE, file, row.names = F, quote = F, sep = ",")
       }
     )
})


}

