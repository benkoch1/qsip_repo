
r.calc.pop <- function(T0, Tt, boot.out.T0, boot.out.Tt, days, var="trt.code", growth.model="exponential", CI=0.90){

  if (growth.model=="linear"){                                         #if growth.model is "linear", calculate r using a linear growth model
    obs.r <- (boot.out.Tt$obs.N.mean)-(boot.out.T0$obs.N.mean)/days
    boot.r <- (boot.out.Tt$boot.N)-(boot.out.T0$boot.N)/days
  }
  else if (growth.model=="exponential"){                              #if growth.model is "exponential", calculate r using an exponential growth model
    obs.r <- log((boot.out.Tt$obs.N.mean)/(boot.out.T0$obs.N.mean))/days
    boot.r <- log((boot.out.Tt$boot.N)/(boot.out.T0$boot.N))/days
  }
  else {                                                              #if the growth.model is anything else, print an error message
    stop(paste("Error: unable to calculate r for the specified growth model '", growth.model, "'", sep=""))
  }
  boot.r.CI <- quantile(boot.r, probs=c((1-CI)/2, 1-((1-CI)/2)), na.rm=T)

  message <- comparison.message.pop(T0=T0, Tt=Tt, boot.out.T0=boot.out.T0, boot.out.Tt=boot.out.Tt, var=var)

  # Collect all output into a list:
   return(list(boot.r=boot.r, 
               obs.r=obs.r, 
               boot.r.mean=mean(boot.r, na.rm=T), 
               boot.r.median=median(boot.r, na.rm=T), 
               boot.r.CI=boot.r.CI, 
               message=message)) 
}
