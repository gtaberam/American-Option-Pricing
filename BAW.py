#This code implements the valuation method for an American option using
# Barone-Adesi & Whaley (BAW), which consists of taking the valuation expression
#of a European option and adding the early exercise premium.
import numpy as np
from scipy.stats import norm


S = 100
N = 1000
T = 1
K = 100
r = 0.05
sigma = 0.20
b=0.02
tol = 0.00001
#We focus on the case where b < r, since in the other case the valuation would be the same as a European option.

#From the mathematical derivation we have made, we get that the valuation of the call option depends on the point S^*,
#a point whose value we will determine in this code using the iterative Newton-Raphson method.

#We define the parameters that we will need for the functions g and dg
M = 2 * r / sigma**2
N0 = 2 * b / sigma**2
XT = 1 - np.exp(-r * T)
q2 = (-(N0 - 1) + np.sqrt((N0 - 1)**2 + 4 * M / XT)) / 2

def d1(s):
    return (np.log(s / K) + (b + 0.5 * sigma**2) * T)/(sigma * np.sqrt(T))

def g(s):
    return s-K    -(s*np.exp((b-r)*T)*norm.cdf(d1(s))-K*np.exp(-r*T)*norm.cdf(d1(s)-sigma*np.sqrt(T)))      -(s/q2 * (1-np.exp((b-r)*T)*norm.cdf(d1(s))))

def dg(s):
    return 1 - np.exp((b - r) * T) * norm.cdf(d1(s)) - 1/q2*(1-np.exp((b-r)*T)*norm.cdf(d1(s))-(np.exp((b-r)*T)*norm.pdf(d1(s)))/(sigma*np.sqrt(T)))

def c(s,T=1):
    return s * np.exp((b-r)*T) * norm.cdf(d1(s)) - K * np.exp(-r*T) * norm.cdf(d1(s) - sigma*np.sqrt(T))

q2_inf = (-(N0 - 1) + np.sqrt((N0 - 1)**2 + 4 * M)) / 2
Sinf = K / (1 - 1/q2_inf)
h2 = -(b * T + 2 * sigma * np.sqrt(T)) * K / (Sinf - K)
starS = K + (Sinf - K) * (1 - np.exp(h2))


while abs(g(starS)) >= tol:

    if dg(starS) > tol:
        starS = starS - g(starS)/dg(starS)
    else:
        print("g'(S_n^*) is too small: ",dg(starS))
        break
    
print("S^* = ",starS)
#Now we have the value of the tangency point such that
#C(S,T) = S-K   if S>=S^*
#C(S,T) = c(S,T) + A_2*(S/S^*)^q2

#We code it
A2 = starS/q2*(1-np.exp((b-r)*T)*norm.cdf(d1(starS)))
def C(s,T=1):
    if S < starS:
        C =c(S,T)+A2*(S/starS)**q2
    else:
        C = S-K
    return C
print("C(",S,",",T,",) = ",C(S,T))
