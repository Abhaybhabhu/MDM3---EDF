import os
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.animation as animation

####WATCH OUT FOR CFL CONDITIONS WITH PARAMETERS

size_x,size_y = 398,148
λ, μ = 1,0.01
h, dt = 0.2,0.1017E-010
p= 7.7

#calculates 2nd spacial derivatives
def d2(deriv,u):
    if deriv == 'dx':
        data = (1/h)*(1/h) *(u[2:-1,1:-2] - 2*u[1:-2,1:-2] + u[0:-3,1:-2])
    elif deriv == "dy" :
        data = (1/h)*(1/h) *(u[1:-2,2:-1] - 2*u[1:-2,1:-2] + u[1:-2,0:-3])
    elif deriv == "dxdy":
        data = (1/h)*(1/h) *(u[2:-1,2:-1] + u[0:-3,0:-3] + 2*u[1:-2,1:-2] - u[0:-3,1:-2] - u[1:-2,0:-3] - u[2:-1,1:-2] -u[1:-2,2:-1] )
    return data
    


class simulation():
    def __init__(self,dims,maxtime, exc_sig = None, loc = None):
        self.dims,self.maxtime, self.time = dims,maxtime,0
        self.disp = np.zeros([dims[0],dims[1],2],dtype=float)
        self.timeslices = np.zeros([dims[0],dims[1],2,maxtime],dtype=float)
        self.signal_in = [exc_sig, loc]
        
    #performs a forward difference step
    def forward_diff(self):
        ux = self.timeslices[...,0,self.time]
        uy = self.timeslices[...,1,self.time]
        out0 = ((dt*dt)/p) * (λ + μ)*(d2("dx",ux) + d2("dxdy",uy)) + μ*(d2("dx",ux) + d2("dy",ux))
        out1 = ((dt*dt)/p) * (λ + μ)*(d2("dy",uy) + d2("dxdy",ux)) + μ*(d2("dx",uy) + d2("dy",uy))
        self.disp[1:-2,1:-2,0] = out0 + 2* ux[1:-2,1:-2] - self.timeslices[1:-2,1:-2,0,self.time - 1]
        self.disp[1:-2,1:-2,1] = out1 + 2* uy[1:-2,1:-2] - self.timeslices[1:-2,1:-2,1,self.time - 1]
        self.timeslices[...,self.time + 1] = self.disp
        self.disp = np.zeros([self.dims[0],self.dims[1],2],dtype=float)
    
    #applies a displacement caused by an external force at each timestep
    def apply_excitation(self):
        if (self.signal_in[1] == None)|(len(self.signal_in[0]) != self.maxtime):
            return
        self.timeslices[self.signal_in[1][0],self.signal_in[1][1],:,self.time] = self.signal_in[0][self.time]
    
    #removes excitation from boundary for proper plotting
    def rm_excitation(self):
        for t in range(len(self.timeslices)):
            self.timeslices[self.signal_in[1][0],self.signal_in[1][1],:,:] = 0
    
    #timestep update
    def update(self):
        self.apply_excitation()
        self.forward_diff()
        
        self.time +=1
        
    #runs simulation from start to finish
    def run(self):
        while self.time < self.maxtime - 1:
            self.update()
            # os.system('cls' if os.name == 'nt' else 'clear')
            print("results " +str(self.time * 100/ self.maxtime) + "% generated")
            self.rm_excitation()
        return self.timeslices

#animates frames from simulation
def animate(data, dt=0.1017e-6, scale=10, clip_val=1.0):
    print("starting...")
    fig, ax = plt.subplots(1, 1, figsize=(12 , 12 * (148/398) ))
    data0 = np.sum(np.abs(data),axis=2)
   
    # Scale and clip to make small changes visible
    data_scaled = np.clip(data0 * scale, -clip_val, clip_val)
    vmin,vmax = np.min(data_scaled),np.max(data_scaled)
    hm = sns.heatmap(data_scaled[...,0], ax=ax,vmin=vmin,vmax=vmax, cbar=True, cmap="inferno") 
    print(data_scaled.shape)
    cbar = hm.collections[0].colorbar
    cbar.set_label("Amplitude (scaled)", rotation=270, labelpad=20)

    def update(frame):
        ax.clear()
        sns.heatmap(np.transpose(data_scaled[...,frame]), ax=ax,vmin=vmin,vmax=vmax,cbar=False, cmap="inferno")
        # Add frame counter / time step
        t = frame * dt
        ax.set_title(f"Frame {frame + 1}/{data_scaled.shape[-1]} | t = {t:.2e} s", fontsize=14)
        print(f"animation {frame * 100 / data_scaled.shape[-1]:.1f}% generated")
    
    ani = animation.FuncAnimation(fig, update, frames=data_scaled.shape[-1], interval=50, blit=False)
    ani.save("wave_graph.gif", writer=animation.PillowWriter(fps=30))
    print("Done!")
    
numframes=1000
t = np.linspace(0,numframes-1,numframes)
exc = np.sin(10*np.pi*(t/246))
sim = simulation([size_x,size_y],numframes,exc,[30, 0])
results = sim.run()
animate(results)

