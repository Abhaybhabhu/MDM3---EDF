import numpy as np
import matplotlib.pyplot as plt

list = []
with open("waveconfig1/ascan000-000-000.dat", "r") as file:
    for i in file:
        list.append(i)

signal = np.array(list)
signal = signal[3:].astype(float)
time = np.linspace(0,len(signal)-1,len(signal))

list2 = []
with open("waveconfig1/ins3000-000.dat", "r") as file:
    for i in file:
        list2.append(i)

y = np.array(list2)
y = y[2:].astype(float).reshape(246, 148, 398)
y1 = y[:,147,100]
y2 = y[:,147,199]
y3 = y[:,147,299]
yPoints = np.array((y1,y2,y3))
minVal = np.min(yPoints[np.nonzero(yPoints)])
yPoints /= minVal



time2 = np.linspace(0, len(y1)-1, len(y1))

fig, axs = plt.subplots(1,3)
axs[0].plot(time2, yPoints[0])
axs[1].plot(time2, yPoints[1])
axs[2].plot(time2, yPoints[2])
plt.show()

# fourierY = np.fft.fft(yPoint)
# freq = np.fft.fftfreq(len(yPoint))
# axs[0].plot(freq, fourierY.real)
# axs[1].plot(freq, fourierY.imag)
# plt.show()