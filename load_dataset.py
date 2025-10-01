import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.animation as animation
import os


dims = [398, 148, 246]
other = [0.2000E-03, 0.2000E-03, 0.1017E-06]

# Format the dataset into a 3d array of images. --> dataset[x][y][time]
def format_dataset(dataset_in):
    dataset = np.zeros(dims)
    index = 0
    for k in range(dims[2]-1):
        for i in range(dims[0]-1):
            for j in range(dims[1]-1):
                dataset[i][j][k] = dataset_in[index]
                index += 1
    return dataset

# Animate heatmaps of the datasets. use formatted dataset
def animate(data): 
    print("starting...")
    fig , ax = plt.subplots(1, 1, figsize = (12, 12))
    def update(frame):
        ax.cla()
        sns.heatmap(data[:][:][frame], ax = ax, cbar = False)   
        os.system('cls' if os.name == 'nt' else 'clear') 
        print(str(frame / 246) + "% generated")  
    ani = animation.FuncAnimation(fig=fig, func=update, frames=dims[2],interval = 1, blit = False)
    writer = animation.PillowWriter(fps=15, bitrate=1800)
    ani.save('wave_graph.gif', writer=writer)
    os.system('cls' if os.name == 'nt' else 'clear') 
    print("Done!")


if __name__ == "__main__":
    #load the datasets
    # data0 = np.loadtxt('waveconfig1/ascan000-000-000.dat',usecols = 0)[2:]
    data1 = np.loadtxt('waveconfig1/ins1000-000.dat',usecols = 0)[2:]
    # data2 = np.loadtxt('waveconfig1/ins2000-000.dat',usecols = 0)[2:]
    # data3 = np.loadtxt('waveconfig1/ins3000-000.dat',usecols = 0)[2:]
    # data4 = np.loadtxt('waveconfig1/ins4000-000.dat',usecols = 0)[2:]
    # data5 = np.loadtxt('waveconfig1/ins5000-000.dat',usecols = 0)[2:]
    
    #format them
    # data0 = format_dataset(data0)
    data1 = format_dataset(data1)
    # data2 = format_dataset(data2)
    # data3 = format_dataset(data3)
    # data4 = format_dataset(data4)
    # data5 = format_dataset(data5)
    
    #animate them
    animate(data1)