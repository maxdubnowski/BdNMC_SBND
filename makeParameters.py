import numpy as np

#start = -1.5228787
#end = 0.4771212
start = -2
end = -0.30102999
numPoints = 41

log_values = np.logspace(start, end, num=numPoints) #* (1/3)
print(log_values)

formatted_values = ' '.join([f'"{value:.2e}"' for value in log_values])

print(formatted_values)




startLin = 0.01
endLin = 0.3
numPointsLin = 40

lin_values = np.linspace(startLin, endLin, num=numPointsLin)
lin_formatted_values = ' '.join([f'"{value:.2e}"' for value in lin_values])
print(lin_formatted_values)
