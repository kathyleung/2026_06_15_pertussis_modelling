function xCDF = hypoExpCDF(lambda1, lambda2, x)

xCDF = 1 - lambda2/(lambda2-lambda1)*exp(-lambda1*x) - lambda1/(lambda1-lambda2)*exp(-lambda2*x);

end