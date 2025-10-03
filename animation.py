import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

list = []
with open("waveconfig1/ins1000-000.dat", "r") as file:
    for i in file:
        list.append(i)
dims = list[0]

pressures = np.array(list[2:]).astype(float)
pressure3d = pressures.reshape(246, 148, 398)
pressure3d = np.flip(pressure3d, 1)

fig, ax = plt.subplots(1,1)

def animation(i):
    frame = pressure3d[i]
    ax.clear()
    ax.imshow(frame)
    return ax

ani = FuncAnimation(fig, animation, frames=len(pressure3d))
plt.show()