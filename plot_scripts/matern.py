# Author: Julia Quero Pérez (792310@unizar.es)
# Date:   August 2025
# Creates a plot comparing the kappa parameter of the Matérn function

# Libraries and constants
import numpy as np
import scipy as sp
import matplotlib.pyplot as plt
import itertools

#'-', '--', '-.', ':', 'None', ' ', '', 'solid', 'dashed', 'dashdot', 'dotted'
style=itertools.cycle(["-","--",":"])

# Other constants for Matérn function
sigma=1
lam=1

def matern(kappa,s,l):
    return (sigma**2/(sp.special.factorial(l-1,exact=False)*2**(l-1)))*((kappa*s)**l)*sp.special.kv(l,kappa*s)

# Generate precision grid points
num = 256  # Plot precision/ nº of points to evaluate
# Interval sides
a = 0.01
b = 10
t = np.linspace(a,b,num+1) # equidistant

##############################################################################
# For plots
##############################################################################
figure, axis=plt.subplots(1,1,figsize=(9,5))
axis.set_title("Función de Matérn para "+r'$\lambda$'+"=1,"+r'$\sigma$'+"=1")

for kap in [0.5,1,3]: # equidistant
    p1 = np.zeros(num+1) # save p[t]

    for i in range(num+1):
        p1[i] = matern(kap,t[i],lam)

    axis.plot(t,p1,color='black',linestyle=next(style),label=r'$\kappa$'+'='+str(kap))

figure.supxlabel('Distancia')
figure.supylabel('Covarianza')
plt.legend()
plt.savefig('/home/julia/Documentos/Uni/c8/TFGMat/plotMaternL1.pdf')

