# -*- coding: utf-8 -*-
"""
Created on Wed Jun 18 19:49:49 2025

@author: ggavi
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation

def f(T0,t):
    return T0

def source(x,t,Temp):
    return Temp*np.sin(40*t)

def sink(x,t,Temp):
    return 0

def u_vec(x,rvec,t,a,N,answer,K):
    answer[0]=K*(-3*rvec[0]+4*rvec[1]-rvec[2])/(2*a)
    answer[1:2*N]=rvec[1:2*N]+K*(h/a**2)*(rvec[2:2*N+1]-2*rvec[1:2*N]+rvec[0:2*N-1])
    #answer[2*N]=-K*(3*rvec[N]-4*rvec[N-1]+rvec[N-2])/(2*a)
    answer[N-x:N+x+1]=h*source(x,t,Temp)+rvec[N-x:N+1+x]+K*(h/a**2)*(rvec[N-x+1:N+2+x]-2*rvec[N-x:N+1+x]+rvec[N-x-1:N+x])
    return answer


a=0.1;h=0.001;L=10;N=int(L/a);K=40;x=N-1;Temp=1500;T=2000
print("Kh/a^2 is:", K*h/a**2)

u=np.zeros([2*N+1,T+1],complex)
rvec=np.zeros([2*N+1],complex)
answer=np.zeros([2*N+1],complex)

#Inital Values
T0=1
u[:,0]=T0
u[0,:]=T0
u[-1,:]=T0


for k in range(1,T+1):
    rvec[:2*N+1]=u[:,k-1]
    k1=h*u_vec(x,rvec,h*(k-1),a,N,answer,K)
    k2=h*u_vec(x,rvec+k1/2,h*(k-1)+h/2,a,N,answer,K)
    k3=h*u_vec(x,rvec+k2/2,h*(k-1)+h/2,a,N,answer,K)
    k4=h*u_vec(x,rvec+k3,h*(k-1)+h,a,N,answer,K)
    rvec=rvec+(k1+2*k2+2*k3+k4)/6
    u[:,k]=rvec[:2*N+1]
    

u_real=np.real(u) 
umin=np.min(u_real)
umax=np.max(u_real)
fig,ax=plt.subplots()
cax=ax.imshow(u_real[:,:1],cmap='hot',aspect='auto',extent=[0,T,0,L],origin='lower',vmin=umin,vmax=umax)


ax.set_xlabel('Time(s)')
ax.set_ylabel('Position along the rod')
ax.set_title('1D Heat Equation')


cbar=fig.colorbar(cax,ax=ax)
cbar.set_label('Temperature(°C)')

def animate(i):
    current_data=u_real[:,:i]
    cax.set_data(current_data)
    cax.set_extent([0,(i)*h,0,L])
    return [cax]

frame_step = 20  
ani=animation.FuncAnimation(fig,animate,frames=range(1,T,frame_step),interval=30,blit=False,repeat=False)
plt.show()
ani.save('Heat_Equation.gif',writer='pillow',fps=30)
