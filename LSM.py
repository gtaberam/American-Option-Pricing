#This code implements the LSM algorithm for pricing American put options

import matplotlib.pyplot as plt
import numpy as np

S = 100
K = 100
T = 1
r = 0.05
sigma = 0.2
M = 10000   #Number of paths
N = 50      #Time steps

Z = np.random.standard_normal((M, N))

dt = T/N
#Discretize the time interval
tt = [j * dt for j in range(N+1)]

SS = np.zeros((M, N+1))
SS[:, 0] = S

#Define the Laguerre polynomials

def l0(s):
    return np.ones(len(s))
def l1(s):
    s = np.array(s)
    return 1 - s
def l2(s):
    s = np.array(s)
    return 1 - 2*s + s**2/2

for j in range(1, N+1):
    # Z[:, j-1] takes the noise for the current step
    SS[:, j] = SS[:, j - 1] * np.exp((r - 0.5 * sigma**2) * dt + sigma * np.sqrt(dt) * Z[:, j - 1])

#Plot the paths (only 100)

plt.figure(figsize=(10, 6))
plt.plot(tt, SS[:100, :].T, alpha=0.5, linewidth=0.8)
plt.axhline(y=K, color='red', linestyle='--', label='Strike K=100')
plt.xlabel('Time')
plt.ylabel('Price')
plt.title('Simulated LSM paths')
plt.legend()
plt.show()

# Initialize cash flows at T
flujo = np.maximum(K - SS[:, -1], 0) * np.exp(-r * T)

# Backward pass
for i in range(N-1, 0, -1):

    # In-the-money paths
    itm = SS[:, i] < K
    S_itm = SS[itm, i]
    Y = flujo[itm] * np.exp(r * i * dt)
    
    # Regression
    X = np.column_stack([l0(S_itm), l1(S_itm), l2(S_itm)])
    beta = np.linalg.lstsq(X, Y, rcond=None)[0]
    C = X @ beta
    
    # Decision
    payoff_inmediato = K - S_itm
    ejercer = payoff_inmediato > C
    
    # Update cash flows
    flujo[itm] = np.where(ejercer, 
                      payoff_inmediato * np.exp(-r * i * dt), 
                      flujo[itm])

precio = np.mean(flujo)
print(f"The American put price is {round(precio, 2)}€")