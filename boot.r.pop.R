
boot.r.pop <- function(T0, Tt, days, vars=c("copies", "tube", "trt.code"), growth.model="exponential", CI=0.90, draws=1000){
  group1 <- boot.pop(X=T0, vars=vars[1:2], CI=CI, draws=draws)
  group2 <- boot.pop(X=Tt, vars=vars[1:2], CI=CI, draws=draws)

  r.out <- r.calc.pop(T0=T0, Tt=Tt, boot.out.T0=group1, boot.out.Tt=group2, days=days, var=vars[3], growth.model=growth.model, CI=CI)
  r.out
}
