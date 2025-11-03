#!/usr/bin/env python3
import numpy as np #library for scientific computing
from matplotlib import pyplot as plt #library to plot graphs
  
def D_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,th):
  D=np.zeros((2,2))
  t1=th[0,0]
  t2=th[1,0]
  D[0,0]=Izz1+Izz2+lc1**2*m1+l1**2*m2+2*np.cos(t2)*l1*lc2*m2+lc2**2*m2
  D[0,1]=Izz2+np.cos(t2)*l1*lc2*m2+lc2**2*m2
  D[1,0]=Izz2+np.cos(t2)*l1*lc2*m2+lc2**2*m2
  D[1,1]=Izz2+lc2**2*m2
  return D

def C_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,th,dth):
  C=np.zeros((2,2))
  t1=th[0,0]
  t2=th[1,0]

  dt1=dth[0,0]
  dt2=dth[1,0]
  
  C[0,0]=-2 * np.sin(t2) * l1 * lc2 * m2 * dt2
  C[0,1]=-np.sin(t2) * l1 * lc2 * m2 * dt2
  C[1,0]= np.sin(t2) * l1 * lc2 * m2 * dt1;
  C[1,1]= 0.0

  return C

def g_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,th,grav):
  gravity=np.zeros((2,1))
  
  t1=th[0,0]
  t2=th[1,0]

  gravity[0,0]=0.0
  gravity[1,0]=0.0

  return gravity

def Jacobian(l1,l2,th):
  J=np.zeros((2,2))
  t1=th[0,0]
  t2=th[1,0]
  J[0,0]=-np.sin(t1)*l1-np.sin(t1+t2)*l2
  J[0,1]=-np.sin(t1+t2)*l2
  J[1,0]=np.cos(t1)*l1+np.cos(t1+t2)*l2
  J[1,1]=np.cos(t1+t2)*l2
  return J
  Ç
def X_forward(th,l1,l2):
  position=np.zeros((2,1))
  t1=th[0,0]
  t2=th[1,0]
  position[0,0]=np.cos(t1)*l1+np.cos(t1+t2)*l2
  position[1,0]=np.sin(t1)*l1+np.sin(t1+t2)*l2
  return position

dt=0.001 #step of time for the simulation

q=np.array([[34.00],[17.00]])*np.pi/180 #initial angles [rad]
dq=np.array([[0.0],[0.0]]) #initial angular velocity [rad/s]
tau=np.array([[0.0],[0.0]]) #initial torque [Nm]

sp_q=q.copy() #initial set point [rad]
d_sp_q=np.array([[0],[0]]) #initial set point, angular velocity [rad/s]
dd_sp_q=np.array([[0],[0]]) #initial set point, angular acceleration [rad/s]

dq=np.array([[0.0],[0.0]]) #initial angular velocity [rad/s]
input=np.array([[0.0],[0.0]]) #initial torque [Nm]
Jprev=np.array([[0.0,0.0],[0.0,0.0]]) #initial Jacobian

m1=1.0 #mass link 1
Mb=0.1 #block mass
m2p=1.0 #mass only link 2
m2=m2p+Mb #mass link 2

l1=1.0 #length link 1
l2=1.0 #length link 2

lc1=0.5 #distance to the center of mass link 1
lc2=(Mb*l2+(l2/2)*m2p)/(Mb+m2p) #distance to the center of mass link 2

Izz1=(1.0/12.0)*(0.1*0.01+l1**2) #inertia link 1
Izz2=m2p*(1.0/12.0)*(0.1*0.01+l2**2)+Mb*lc2**2 #Parallel axis theorem

grav=9.81 #gravity

Jeff1=Izz1+m1*lc1**2 #effective inertia of link 1 in the motor 
Jeff2=Izz2+m2*lc2**2 #effective inertia of link 2 in the motor

K1=0.1 #voltage vs torque, motor 1
K2=0.1 #voltage vs torque, motor 2

Beff1=0.001 #angular velocity, friction gain, motor 1
Beff2=0.001 #angular velocity, friction gain, motor 2

red1=1 #reduction relation, link-motor 1 (we assume motor is connected directly to motor)
red2=1 #reduction relation, link-motor 2 (we assume motor is connected directly to motor)

#begin control parameters
omega=10
K0_control=                #matrix gain for inverse dynamics
K1_control=                #matrix gain for inverse dynamics

def X_setpoint(t): #this function should return the cartesian setpoint position
  if 0<=t and t<3:
    return (0.4, 1.6, 0.0)
  if 3<=t and t<6:
    return (-1.2, -0.6, 0.0)
  if 6<=t and t<9:
    return (-0.6, 1.2, 0.0)
  if 9<=t and t<12:
    return (1.6, 0.4, 0.0)
  if 12<=t and t<=15:
    return (-0.4, -1.6, 0.0)
  if t>15:
    return (0.6, 1.2, 0.0)

alpha_inv_kin = 0.005     #inverse kinematics coefficient

#end control parameters

th1=[] #array to graph, theta 1
th2=[] #array to graph, theta 2

th1_sp=[] #array to graph, set point theta 1
th2_sp=[] #array to graph, set point theta 2

x=[] #array to graph, x
y=[] #array to graph, y

x_sp=[] #array to graph, set point x
y_sp=[] #array to graph, set point y

t0=0 #simulation start time 
tf=20 #simulation end time

time_list=np.arange(t0,tf,dt)

for t in time_list:

  th1.append(q[0,0]*180/np.pi) #array to graph, theta 1 [deg]
  th2.append(q[1,0]*180/np.pi) #array to graph, theta 2 [deg]

  th1_sp.append(sp_q[0,0]*180/np.pi) #array to graph, set point theta 1 [deg]
  th2_sp.append(sp_q[1,0]*180/np.pi) #array to graph, set point theta 2 [deg]

  D=D_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,q)
  C=C_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,q,dq)
  g=g_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,q,grav)
  JM=np.diagflat(np.array([(Jeff1)/(red1**2),(Jeff2)/(red2**2)])) #matrix of inertias
  BM=np.diagflat(np.array([(Beff1)/(red1**2),(Beff2)/(red2**2)])) #matrix of friction
  ddq=np.linalg.inv(D+JM)@(input-C@dq-BM@q-g) #dynamic simulation
  dq=dq+dt*ddq #update, angular velocities
  q=q+dt*dq #update, theta angles

  actual_position=X_forward(q,l1,l2)
  x.append(actual_position[0,0]) #array to graph, x
  y.append(actual_position[1,0]) #array to graph, y

  x_sp.append(X_setpoint(t)[0,0]) #array to graph, set point x
  y_sp.append(X_setpoint(t)[1,0]) #array to graph, set point y
  
  #begin inverse kinematics
  error_kinematic=X_setpoint(t)-actual_position
  J=Jacobian(l1,l2,q)
  Jp=                #pseudoniverse of Jacobian
  dt_aux=
  sp_q_new=
  d_sp_q_new=(sp_q_new-sp_q)/dt
  dd_sp_q=(d_sp_q_new-d_sp_q)/dt
  sp_q=sp_q_new.copy()
  d_sp_q=d_sp_q_new.copy()
  #end inverse kinematics

  #begin inverse dynamic control
  h=
  v=
  input=
  #end inverse dynamic control

plt.figure(0)
plt.figure(figsize=(8, 4),dpi=100)
plt.plot(time_list,th1,'g') 
plt.plot(time_list,th2,'b')
plt.plot(time_list,th1_sp,'g--') 
plt.plot(time_list,th2_sp,'b--')
plt.legend(["$\Theta_1$","$\Theta_2$","set point-$\Theta_1$","set point-$\Theta_2$"])
plt.title("Set point angle computed by Inverse kinematics")
plt.xlabel("Time [s]")
plt.ylabel("[deg]")
plt.grid()

plt.figure(1)
plt.figure(figsize=(8, 4),dpi=100)
plt.plot(time_list,x,'g') 
plt.plot(time_list,y,'b')
plt.plot(time_list,x_sp,'g--') 
plt.plot(time_list,y_sp,'b--')
plt.legend(["$x$","$y$","set point-$x$","set point-$y$"])
plt.title("Cartesian position of the end effector")
plt.xlabel("Time [s]")
plt.ylabel("[m]")
plt.grid()

plt.show()