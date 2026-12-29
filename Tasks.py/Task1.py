import numpy as np

# Algorithm parameters
M = 10000          # M -- the number of simulations
N = 1              # N -- the number of time steps
dt = 0.0           # time step

# Gaussian Levy model parameters
sigma = 0.3        # volatility
gam0 = 0.2         # drift

# Asset parameters
h = 0.15           # X-loss level

# VaR and iVaR parameters
gamma = 0.99       # confidence level
T = 10. / 252.     # time horizon (1 business day = 1/252 of a year)

k = 0              # current sample path
t = 0              # current time step
cross = 0          # number of crossing events
index = 0          # VaR index
VaR = 0.0          # VaR(X)
iVaR = 0.0         # iVaR(X)
w = 0.0            # loss level hitting risk

# Random number generator
rng = np.random.Generator(np.random.MT19937(0))

# Vectors of samples
X = np.zeros(M)
MX = np.zeros(M)

# Example of sampling from the standard normal distribution
print("Sample from the standard normal distribution: {:.4f}".format(rng.standard_normal()))

# Example of sampling from the uniform distribution
print("Sample from the uniform distribution[0,1]:   {:.4f}".format(rng.random()))


# Computing loss level hitting risk over horizon

# Without partition of the time period
N = 1
cross = 0
dt = T / N

for k in range(M):

    # Sampling from Gaussian Levy model
    X[k] = sigma * np.sqrt(dt) * rng.standard_normal() + gam0 * dt

    # Check if the barrier is crossed
    if X[k] > h:
        cross = cross + 1

# Estimate the risk
w = float(cross) / M

print("N=1 risk to hit loss level at {:.2f} is equal to {:.8f}".format(h, w))


# With partition of the time period
N = 10
cross = 0
dt = T / N

for k in range(M):

    # Sampling from Gaussian Levy model
    X[k] = 0

    for t in range(N):
        X[k] = X[k] + sigma * np.sqrt(dt) * rng.standard_normal() + gam0 * dt

    # Check if the barrier is crossed
    if X[k] > h:
        cross = cross + 1

# Estimate the risk probability
w = float(cross) / M

print("N=10 risk to hit loss level at {:.2f} is equal to {:.8f}".format(h, w))


# VaR(X) computation

# Sort the vector X in increasing order
X.sort()

# Find the index corresponding to gamma
index = int(gamma * M) - 1

print("Value-at-Risk index= {}".format(index))

# Find and print VaR
VaR = X[index]

print("VaR(X) = {:.15f} at confidence level {:.2f}".format(VaR, gamma))


# iVaR(X) computation

N = 10
dt = T / N

for k in range(M):

    # Sampling supremum from Gaussian Levy model
    X[k] = 0
    MX[k] = 0

    for t in range(N):

        X[k] = X[k] + sigma * np.sqrt(dt) * rng.standard_normal() + gam0 * dt

        # Simulate the supremum process and put it into vector MX
        if X[k] > MX[k]:
            MX[k] = X[k]

# Sort the vector MX in increasing order
MX.sort()

# Find the index corresponding to iVaR_gamma(X_T)
index = int(gamma * M) - 1

print("intra horizon Value-at-Risk index= {}".format(index))

# Find and print iVaR
iVaR = MX[index]

print("iVaR(X) = {:.15f} at confidence level {:.2f}".format(iVaR, gamma))


# End of iVaR computation
