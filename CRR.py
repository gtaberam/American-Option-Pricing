#This code implements the CRR tree with node-by-node comparison of the
# exercise value against the continuation value
#We start by discretizing time T into N steps of length T/N to build
# the binomial tree with up and down factors, u and d, respectively

import numpy as np

S = 100
N = 1000
T = 1
K = 100
r = 0.05
sigma = 0.20

def CRR(S, N, T, K, r, sigma):
    #We define the time step
    dt = T / N
    r_dt = r*dt
    #We define the up factor and the down factor
    u = np.exp(sigma * np.sqrt(dt))
    d = np.exp(-sigma * np.sqrt(dt))
    #We define the risk-neutral probability
    p = (1+r_dt - d) / (u - d)

    # We only take the last row of the asset price tree
    # matrix.
    j = np.arange(N + 1)
    S_T = S * u**j * d**(N - j)

    # Option value at maturity
    V = np.maximum(S_T - K, 0)

    # We move backwards in time to obtain the fair price of
    # the option at time 0
    for i in range(N - 1, -1, -1):
        j = np.arange(i + 1)
        S_i = S * u**j * d**(i - j)
        A = (1/(1+r_dt)) * (p * V[1:i+2] + (1 - p) * V[0:i+1]) #Value of waiting
        V = np.maximum(A, np.maximum(S_i - K, 0)) #Best decision

    return V[0]

print("The option's price at time 0 is ", round(CRR(S, N, T, K, r, sigma),2))
