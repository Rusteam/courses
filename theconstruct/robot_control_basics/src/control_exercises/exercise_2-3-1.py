#!/usr/bin/env python3
import numpy as np
from matplotlib import pyplot as plt 

#  inertia matrix
def D_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,th):
  D=np.zeros((2,2))
  t1=th[0,0]
  t2=th[1,0]
  
  # start
  D[0,0]= m1*(lc1**2) + 2 * l1 * lc2 * m2 * np.cos(t2) + m2 * (lc2**2) + (l1**2) * m2 + Izz1 + Izz2
  D[0,1]= l1 * m2 * lc2 * np.cos(t2) + m2 * (lc2 ** 2) + Izz2
  D[1,0]= l1 * m2 * lc2 * np.cos(t2) + m2 * (lc2 ** 2) + Izz2
  D[1,1]= m2 * (lc2 ** 2) + Izz2
  # end
    
  return D

#  coriolis term
def C_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,th,dth):
  C=np.zeros((2,2))
  t1=th[0,0]
  t2=th[1,0]

  dt1=dth[0,0]
  dt2=dth[1,0]
  
  # start
  C[0,0]= -2 * l1 * m2 * lc2 * dt2 * np.sin(t2)
  C[0,1]= -1 * l1 * m2 * lc2 * dt2 * np.sin(t2)
  C[1,0]= l1 * m2 * lc2 * dt1 * np.sin(t2)
  C[1,1]=0
  # end
  return C

# gravity vector
def g_robot(m1,m2,l1,l2,lc1,lc2,Izz1,Izz2,th,grav):
  gravity=np.zeros((2,1))
  
  t1=th[0,0]
  t2=th[1,0]
  
  # start
  gravity[0,0]= 0  #grav * m1 * lc1 * np.cos(t1) + grav * m2 * lc2 * np.cos(t1 + t2) + grav * l1 * m2 * np.cos(t1)
  gravity[1,0]= 0  #grav * m2 * lc2 * np.cos(t1 + t2)
  # end

  return gravity