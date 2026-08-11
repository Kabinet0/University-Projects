import math
import matplotlib.pyplot as plt

G = 9.80665
CNHeight = 533.3
GroundDensity = 1.225
CNMass = 117910000

HydrogenDensity = 0.08375

SkinThickness = 0.002
AluminumDensity = 2700

ScaleHeight = 8500

DragCoeff = 0.47

def GetTotalMass(r):
    AirshipVolume = (4 * math.pi * pow(r, 3)) / 3

    GasMass = AirshipVolume * HydrogenDensity
    AirshipMass = (4 * math.pi * pow(r, 2)) * SkinThickness * AluminumDensity   
    return CNMass + GasMass + AirshipMass

def CalculateAcceleration(r, h, v):
    CrossSectionArea = math.pi * pow(r, 2)

    AirshipVolume = (4 * math.pi * pow(r, 3)) / 3 # recalculating this pmo but I just don't care

    TotalMass = GetTotalMass(r)

    AirDensity = GroundDensity * math.exp(-h/ScaleHeight)

    FGravity = TotalMass * G
    FBuoyancy = AirDensity * G * AirshipVolume
    FDrag = 0.5 * DragCoeff * AirDensity * CrossSectionArea * pow(v, 2) * math.copysign(1, v)

    FNet = FBuoyancy - FGravity - FDrag
    return FNet / TotalMass

def EquilibriumHeight(r):
    return -ScaleHeight * math.log((GetTotalMass(r) * 3) / (math.pi * 4 * pow(r, 3) * GroundDensity))

class Sim:
    def __init__(self, r):
        h = CNHeight + (r) 
        v = 0
        t = 0

        self.topTime = -1

        self.r = r

        self.heightList = []
        self.timeList = []

        self.heightList.append(h)
        self.timeList.append(t)

        self.equilibrium = EquilibriumHeight(r)

        while t < simulationTime:
            v = v + (CalculateAcceleration(r, h, v) * timestep)
            h = h + (v * timestep)    

            t = t + timestep

            self.heightList.append(h)
            self.timeList.append(t)

            if h >= self.equilibrium and self.topTime < 0:
                self.topTime = t




#Config
r0 = 305.23815143
timestep = 1
simulationTime = 1000

sim1 = Sim(400)
sim2 = Sim(320)

fig1, ax1 = plt.subplots() # ts so python core

ax1.plot(sim1.timeList, sim1.heightList, label = "r = " + str(sim1.r) + "m", color="red")
ax1.axhline(y=sim1.equilibrium, color='r', linestyle='--')

ax1.plot(sim2.timeList, sim2.heightList, label = "r = " + str(sim2.r) + "m", color="blue")
ax1.axhline(y=sim2.equilibrium, color='b', linestyle='--')

ax1.set_xlabel("Time")
ax1.set_ylabel("Height")
ax1.legend()


minR = 310
maxR = 1000
stepSize = 1

radiusList = []
equilibriumList = []
flightTimeList = []


for i in range(int((maxR - minR) / stepSize)):
    chosenR = minR + (i * stepSize)
    radiusList.append(chosenR)
    equilibriumList.append(EquilibriumHeight(chosenR))
    flightTimeList.append(Sim(chosenR).topTime)
    
fig2, ax2 = plt.subplots()

ax2.plot(radiusList, equilibriumList, color="red")

ax2.set_xlabel("Radius")
ax2.set_ylabel("Equilibrium Height")


fig3, ax3 = plt.subplots()

ax3.plot(radiusList, flightTimeList, color="red")

ax3.set_xlabel("Radius")
ax3.set_ylabel("First Equilibrium Crossing Time")

plt.show()

    


    