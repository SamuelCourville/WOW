import numpy as np

class ThermalConduction:
    # Heat (J) conducted into the fixed-temperature surface cell by the last call of
    # finiteVolumeStep (for the energy budget)
    last_surface_heat = 0.0

    def calcStep(Cp, K, rho, DR, timeC): # WRONG!
        if timeC<5*3.1558e+13: # 3myr
            return 3.1558e+12 # debugging test
        alpha = K/(Cp*rho)
        DT = np.min(DR**2/alpha/3)
        return DT

    def timeStep(Cp, K, rho, Rads, timeC, early_myr=None, factor=1.0):
        '''
            Length of the next time step (s), from the cell thicknesses (by default unchanged
            from the original scheme so that time steps do not depend on the conduction scheme)
                early_myr - step before 5 Myr (Myr; None = the original 0.1 Myr)
                factor - multiplies the step after 5 Myr
        '''
        DR = np.diff(Rads, append=0)
        DR[-1] = DR[-2]
        dt = ThermalConduction.calcStep(Cp, K, rho, DR, timeC)
        if timeC < 5*3.1558e+13:  # calcStep's fixed early step
            return dt if early_myr is None else early_myr*3.1558e+13
        return dt*factor

    def finiteVolumeStep(T, Cp, K, mass, bot, top, dt):
        '''
            One implicit (backward Euler) conduction step in a sphere of shells, in
            finite-volume form: each cell's heat (mass * Cp * T) changes by the heat flowing
            through its lower and upper faces, so energy is conserved exactly and cells of
            any thickness are handled. The flow across the face between cells i and i+1 is
            G (T_i+1 - T_i), with G = 4 pi r_face^2 / (half-thickness_i / K_i +
            half-thickness_i+1 / K_i+1) (the two half-cells conduct in series). The centre
            cell has no lower face. The outer cell is the fixed-temperature surface.
                T, Cp, K, mass - per cell (K, J/kg/K, W/m/K, kg)
                bot, top - inner and outer radius of each cell (m)
                dt - time step (s)
            Returns the new temperatures; the heat conducted into the surface cell (J) is
            stored in ThermalConduction.last_surface_heat.
        '''
        T = np.asarray(T, float)
        nc = len(T)
        half = 0.5 * (np.asarray(top, float) - np.asarray(bot, float))
        r_face = np.asarray(top, float)[:-1]                       # face between i and i+1
        G = 4 * np.pi * r_face**2 / (half[:-1] / K[:-1] + half[1:] / K[1:])
        C = np.asarray(mass, float) * np.asarray(Cp, float) / dt   # J/K per second

        # tridiagonal system for cells 0..nc-2 (cell nc-1 fixed)
        n = nc - 1
        lower = np.zeros(n); diag = np.zeros(n); upper = np.zeros(n); rhs = C[:n] * T[:n]
        for i in range(n):
            diag[i] = C[i]
            if i > 0:
                diag[i] += G[i-1]
                lower[i] = -G[i-1]
            diag[i] += G[i]
            if i < n - 1:
                upper[i] = -G[i]
            else:
                rhs[i] += G[i] * T[nc-1]
        # Thomas algorithm
        cp_ = np.zeros(n); dp_ = np.zeros(n)
        cp_[0] = upper[0] / diag[0]; dp_[0] = rhs[0] / diag[0]
        for i in range(1, n):
            m = diag[i] - lower[i] * cp_[i-1]
            cp_[i] = upper[i] / m
            dp_[i] = (rhs[i] - lower[i] * dp_[i-1]) / m
        U = np.empty(nc)
        U[n-1] = dp_[n-1]
        for i in range(n - 2, -1, -1):
            U[i] = dp_[i] - cp_[i] * U[i+1]
        U[nc-1] = T[nc-1]
        ThermalConduction.last_surface_heat = G[nc-2] * (U[nc-2] - T[nc-1]) * dt
        return U

    def thermalCondStep(T,Cp,K,rho,Rads,k,timeC):
        '''
            The original conduction step (kept for comparison; WOW.conduction_scheme =
            "legacy"). It is consistent only on a grid of equal cell thicknesses: the
            second-derivative weights use the product of two cell thicknesses, the
            spherical term uses the cell index as r/dr, and it is not in conservative form,
            so on WOW's grid it does not converge and does not conserve energy (see
            regression/test_conduction.py).
        '''
        nc = len(T)

        C = Rads
        DR = np.diff(C,append=0)
        DR[-1]=DR[-2]

        DT = ThermalConduction.calcStep(Cp,K,rho,DR,timeC)

        D=np.zeros((nc,3))

        for i in range(0,nc):
            for j in range(0,3):
                if i==0:
                    D[0,j]=K[0]/(rho[i]*Cp[0])
                elif i==nc-1:
                    D[nc-1,j]=K[nc-1]/(rho[i]*Cp[nc-1])
                else:
                    D[i,j]=(K[i]+K[i+(j-1)])/(rho[i]*Cp[i])/2.0

        dn = D[:,1]
        dp = D[:,2]
        dm = D[:,0]

        diagU = np.zeros(nc)
        diagC = np.zeros(nc)
        diagL = np.zeros(nc)

        for i in range(1,nc-1):
            diagL[i] = DT/(2.0*DR[i]*DR[i+1])*(dn[i]/(i)-dm[i])
            diagC[i] = 0.5+DT/(2.0*DR[i]*DR[i+1])*(dp[i]+dm[i])
            diagU[i] = -DT/(2.0*DR[i]*DR[i+1])*(dn[i]/(i)+dp[i])

        diagC[0] = 0.5 + DT/(DR[0]**2)*dn[0]
        diagU[0] = -DT/(DR[0]**2)*dn[0]

        # Calc source
        Hadd = np.zeros(nc)
        for i in range(0,nc-1):
            Hadd[i] = 0.5*T[i] #+DT*H[i]/(2*Cp[i])
        Hadd[nc-2]=Hadd[nc-2]+DT/(2*DR[nc-2]**2)*(dn[nc-2]/(nc-2)+dp[nc-2])*T[nc-1]

        # Solve
        U = np.zeros(nc)
        GAM = np.zeros(nc)

        BET=diagC[0]
        U[0] = Hadd[0]/BET
        U[-1]=T[-1]

        for i in range(1,nc-1):
            GAM[i]=diagU[i-1]/BET
            BET=diagC[i]-diagL[i]*GAM[i]
            U[i] = (Hadd[i]-diagL[i]*U[i-1])/BET
        for i in range(nc-2,-1,-1):
            U[i]=U[i]-GAM[i+1]*U[i+1]

        return U,DT
