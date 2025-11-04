import os
import numpy as np
import torch as t
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.animation as animation

t.cuda.empty_cache()


####WATCH OUT FOR CFL CONDITIONS WITH PARAMETERS

size_x,size_y = 60,60
λ, μ = 55.25,25.95
h, dt = 0.0002,0.1017E-6
p= 7.850

#calculates 2nd spacial derivatives
def d2(deriv,u):
    if deriv == 'dx':
        data = (1/(h*h)) *(u[2:-1,1:-2] - 2*u[1:-2,1:-2] + u[0:-3,1:-2])
    elif deriv == "dy" :
        data = (1/(h*h)) *(u[1:-2,2:-1] - 2*u[1:-2,1:-2] + u[1:-2,0:-3])
    elif deriv == "dxdy":
        data = (1/(4*h*h)) *(u[2:-1,2:-1] + u[0:-3,0:-3] - u[2:-1,0:-3] -u[0:-3,2:-1])
    return data

#calculates 1st spacial derivatives
def d1(deriv,u):
    if deriv == 'dx':
        data = (1/(2*h))*(u[2:-1,1:-2] - u[0:-3,1:-2])
    elif deriv == 'dy':
        data = (1/(2*h))*(u[1:-2,2:-1] - u[1:-2,0:-3])
    return data

#calculates div and curl of wavefield
def div_curl(ux,uy):
    div = d1('dx',ux) + d1('dy',uy)
    curl = d1('dx',uy) - d1('dy',ux)
    return div,curl
    


class simulation():
    def __init__(self,dims,maxtime, exc_sig = None, loc = None):
        self.dims,self.maxtime, self.time = dims,maxtime,0
        self.disp = t.zeros([dims[0],dims[1],2],dtype=float,device = 'cuda')
        self.disp10 = t.zeros([dims[0],dims[1],2,11],dtype=float,device = 'cuda')
        #self.disp10[30,0,0,0:] = 10
        print(1)
        self.timeslices = t.zeros([dims[0],dims[1],2,maxtime],dtype=float,device = 'cuda')
        self.div_curl = t.zeros([dims[0],dims[1],2,maxtime],dtype=float,device = 'cuda')
        print(2)
        self.signal_in = [exc_sig, loc]
        
    #performs a forward difference step
    def forward_diff(self,i):
        ux = self.disp10[...,0,i]
        uy = self.disp10[...,0,i]
        out0 = ((dt*dt)/p) *( (λ + μ)*(d2("dx",ux) + d2("dxdy",uy)) + μ*(d2("dx",ux) + d2("dy",ux)))
        out1 = ((dt*dt)/p) *( (λ + μ)*(d2("dy",uy) + d2("dxdy",ux)) + μ*(d2("dx",uy) + d2("dy",uy)))
        self.disp[1:-2,1:-2,0] = out0 + 2* ux[1:-2,1:-2] - self.disp10[1:-2,1:-2,0,i - 1]
        self.disp[1:-2,1:-2,1] = out1 + 2* uy[1:-2,1:-2] - self.disp10[1:-2,1:-2,1,i - 1]
        self.disp10[...,i + 1] = self.disp
        self.disp = t.zeros([self.dims[0],self.dims[1],2],dtype=float,device = 'cuda')
    
    def _10step(self):
        for j in range(100):
            self.apply_excitation()
            for i in range(9):
                self.forward_diff(i+1)
                #print("max:")
                #print(t.max(self.disp10))
                self.disp10[...,:,0:2] = self.disp10[...,:,9:]
        self.timeslices[...,:,self.time] = self.disp10[...,:,0]
        self.div_curl[1:-2,1:-2,0,self.time],self.div_curl[1:-2,1:-2,1,self.time] = div_curl(self.disp10[...,0,0],self.disp10[...,1,0])         
            
    #applies a displacement caused by an external force at each timestep
    def apply_excitation(self):
        if (self.signal_in[1] == None):
            return
        #skips first 10μs to avoid indexing errors
        if (self.time == 0):
            return

        ##NEED TO FIND OUT WHY Y-EXCITEMENT DOES NOTHING

        self.disp10[self.signal_in[1][0],self.signal_in[1][1],0,:] = self.signal_in[0][self.time*10 - 1:self.time*10]
    
    #removes excitation from boundary for proper plotting
    def rm_excitation(self):
        for i in range(len(self.timeslices)):
            self.timeslices[self.signal_in[1][0],self.signal_in[1][1],:,:] = 0
    
    #timestep update
    def update(self):
        self._10step()
        print("max:")
        print(t.max(self.timeslices[...,:,self.time]))
        print("min:")
        print(t.min(self.timeslices[...,:,self.time]))
        self.time +=1
        
    #runs simulation from start to finish
    def run(self):
        while self.time < self.maxtime - 1:
            self.update()
            #os.system('cls' if os.name == 'nt' else 'clear')
            print("results " +str(self.time * 100/ self.maxtime) + "% generated")
        self.rm_excitation()
        return self.timeslices

#animates frames from simulation
def animate(data, dt=0.1017e-6, scale=100, clip_val=5):
    print("starting...")
    fig, ax = plt.subplots(1, 1, figsize=(12 , 12* (148/398) ))
    data0 = t.sum(t.abs(data),axis=2)
   
    # Scale and clip to make small changes visible
    data_scaled = t.clip(data0 * scale, -clip_val, clip_val)
    vmin,vmax = t.min(data_scaled),t.max(data_scaled)
    hm = sns.heatmap(data_scaled[...,0].detach().cpu().numpy(), ax=ax,vmin=vmin,vmax=vmax, cbar=True, cmap="inferno") 
    cbar = hm.collections[0].colorbar
    cbar.set_label("Amplitude (scaled)", rotation=270, labelpad=20)

    def update(frame):
        ax.clear()
        sns.heatmap((data_scaled[...,frame].transpose(0,1)).detach().cpu().numpy(), ax=ax,vmin=vmin,vmax=vmax,cbar=False, cmap="inferno")
        # Add frame counter / time step
        t = frame * 0.1017e-3
        ax.set_title(f"Frame {frame + 1}/{data_scaled.shape[-1]} | t = {t:.2e} s", fontsize=14)
        os.system('cls' if os.name == 'nt' else 'clear')
        print(f"animation {frame * 100 / data_scaled.shape[-1]:.1f}% generated")
    
    ani = animation.FuncAnimation(fig, update, frames=data_scaled.shape[-1], interval=50, blit=False)
    ani.save("wave_graph.gif", writer=animation.PillowWriter(fps=30))
    print("Done!")
    
# Load synthetic ascan
#data_list = []
#with open("waveconfig1/ins3000-000.dat", "r") as file:
#    for line in file:
#        data_list.append(line)
        
def imaging(fresults,bresults):
    bw = t.flip(bresults,axis=-1)
    fw = fresults
    image = t.sum(t.sum(bw * fw,dims=-1),axis=-1)
    sns.heatmap(image.detach().cpu().numpy(),cmap="seismic")
    plt.show() 

# pressures = t.tensor(data_list[2:]).astype(float)
# asc = pressures.reshape(246, 148, 398) 
# asc = t.flip(asc, 1)
# asc = 1E17* asc[:,0,346]    
numframes=240
time = t.linspace(0,(numframes*1000)-1,numframes*1000,device = 'cuda')

exc = 10*((0.005*np.pi*time).sin())
exc[29999:] = 0

sim= simulation([size_x,size_y],numframes,exc,[30, 0])
resultsf = sim.run()
sns.heatmap((t.sum(t.abs(resultsf),axis=2)[...,-1]).detach().cpu().numpy(),cmap="inferno")
plt.show() 

#rtm =simulation([size_x,size_y],numframes,t.flip(exc,[0]),[346, 0])
#resultsb = rtm.run()
#sns.heatmap((t.sum(t.abs(resultsb),axis=2)[...,-1]).detach().cpu().numpy(),cmap="inferno") 
#plt.show()
animate(resultsf)

#imaging(resultsf,resultsb)

