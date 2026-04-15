import numpy as np
from scipy.linalg import eigh_tridiagonal
import matplotlib.pyplot as plt


def simpson(y):
        integ_simp=[]
        N=1001
        a=10
        x_0=-a
        x_f=a
        h=(x_f-x_0)/(N-1)
        integ_simp=h*((y[0]**2)/3+((y[1:len(y)-1:2]**2).sum()*4/3)+((y[2:len(y)-2:2]**2).sum()*2/3)+(y[len(y)-1]**2)/3) #se c'è qualche problema indagare qui
        return integ_simp



def main():
    N=1001
    a=10
    ht=1
    m=1
    e=1
    kappa=1
    x_0=-a
    x_f=a
    
    h=(x_f-x_0)/(N-1)
    y=np.zeros(1001)
    
    a_i=np.zeros(1001)
    for i in range (N):
        a_i[i]=-ht**2/(2*m) #inserimento coefficienti davanti alla derivata seconda, sono tutti a_i uguali
    

    arm=input("Calcolo 0 con potenziale costante, 1 armonico: ")
    
    if(int(arm)==0):
        c_i=np.zeros(1001)
        for j in range (N):
            c_i[j]=0    #inserimento coefficienti della y

    else:
        x=np.zeros(N)
        c_arm=np.zeros(1001) #potenziale armonico
        for j in range (N):
            x[j]=-a+h*j
            c_arm[j]=(kappa/2)*(x[j]**2)
        
    l_i=np.zeros(999)   #inizializzazione degli elementi sopra e sotto la diagonale
    d_i=np.zeros(1000)  #elementi sulla diagonale
    d_i_arm=np.zeros(1000)

    for k in range (0,N-2):
        l_i[k]=a_i[k]/(h**2)

    if(int(arm)==0):
        for p in range(0,N-1):
            d_i[p]=-2*a_i[p]/(h**2)+c_i[p] #aggiorna elementi sulla diagonale con pot costante
        w,psi=eigh_tridiagonal(d_i, l_i)
        en=np.zeros(5)
        for i in range (1,5):
            en[i]=(ht*(3.14**2)*i**2)/(8*m*a**2)
        print (w[0:4])
        print(en[1:5])
        psipsi=[]
        for i in range(len(w)):
            psipsi.append(psi[:,i])
            integral=simpson(psipsi[i])
            psipsi[i]=psipsi[i]/np.sqrt(integral)
        xx = np.linspace(-a, a, N-1)
        for j in range(5):
            plt.plot(xx,psipsi[j])
        
    else:
        for p in range(0,N-1):
            d_i_arm[p]=-2*a_i[p]/(h**2)+c_arm[p]
        w_arm, psi_arm=eigh_tridiagonal(d_i_arm, l_i)
        en_arm=np.zeros(5)
    
        for i in range(1,5):
            en_arm[i]=ht*np.sqrt(kappa/m)*(i-0.5)
        print(w_arm[0:4])
        print(en_arm[1:5])

        psipsiarm=[]
    #normalizzazione degli autovettori psi, psi_arm
        for i in range(len(w_arm)):
            psipsiarm.append(psi_arm[:,i])
            integral2=simpson(psipsiarm[i])
            psipsiarm[i]=psipsiarm[i]/np.sqrt(integral2)
        xx = np.linspace(-a, a, N-1)
        for j in range(5):
            plt.plot(xx,psipsiarm[j]) 
    

    plt.show()    


    

    

if __name__=="__main__":
    main()
