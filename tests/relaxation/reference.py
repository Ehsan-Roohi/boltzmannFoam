"""Independent, homogeneous weak-form audit. This is not a reacting flow solution."""
import math as m
import json, csv
from pathlib import Path
from scipy.integrate import quad
import numpy as np
k=1.380649e-23
T=273.15
mass=66.3e-27
p=88415.
n=p/(k*T)
theta=k*T/mass
d=0.411e-9
omega=0.81
alpha=1.4
s=omega-.5
nu0=4*n*d*d*m.sqrt(m.pi*theta)
tau=1/nu0
def mu1(a):
    return (5*(a+1)*(a+2)*m.sqrt(mass*k*T/m.pi)
            /(4*a*(5-2*omega)*(7-2*omega)*d*d))
