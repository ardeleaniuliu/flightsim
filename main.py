import numpy as np
import math
import matplotlib.pyplot as plt

x_data = []
y_data = []
alpha_data = []
energy_data = []

class Planet:
    def __init__(self, g = 9.81, rho = 1.225):
        self.g = g  # Instance attribute
        self.rho = rho  # Instance attribute

class Aircraft:
    def __init__(self, m = 1000, Ixx = 2800, Iyy = 4400, Izz = 7200, 
                 wing_area = 16.2, wing_span = 11, wing_chord = 1.5, 
                 CL0 = 0.2, CL_alpha = 5.5, CD0 = 0.03, K = 0.08, 
                 Cm0 = 0.02, Cm_alpha = -1.2, Cy_beta = -0.9, 
                 Cl_beta = -0.12, Cn_beta = 0.25, Cz_delta_e = -0.8,
                 Cm_delta_e = -0.5 , Cy_delta_a = 0.08, Cl_delta_a = 0.09, 
                 Cn_delta_a = 0.02, engine_offset = 1):
        self.m = m  # Instance attribute
        self.Ixx = Ixx  
        self.Iyy = Iyy  
        self.Izz = Izz  
        self.wing_area = wing_area
        self.wing_span = wing_span
        self.wing_chord = wing_chord
        self.CL0 = CL0
        self.CL_alpha = CL_alpha
        self.CD0 = CD0
        self.K = K
        self.Cm_alpha = Cm_alpha
        self.Cm0 = Cm0
        self.Cy_beta = Cy_beta
        self.Cl_beta = Cl_beta
        self.Cn_beta = Cn_beta
        self.Cz_delta_e = Cz_delta_e
        self.Cm_delta_e = Cm_delta_e
        self.Cy_delta_a = Cy_delta_a
        self.Cl_delta_a = Cl_delta_a
        self.Cn_delta_a = Cn_delta_a
        self.engine_offset = engine_offset        
class BodyState:
    x = 0 # class attribute
    y = 0
    z = 1000
    U = 75
    V = 0
    W = 0
    phi = 0 # roll
    theta = 0 # pitch
    psi = 0 # yaw
    P = 0 # roll rate
    Q = 0
    R = 0
    
state_b = BodyState()
airplane = Aircraft()
earth = Planet()
# print(airplane.m, earth.g)

# state_b.x
# state_b.U
# print("state_b.x = ", state_b.x)
# print("state_b.U = ", state_b.U)

time = 0
dt = 0.001
for t in range(0,120000):
    time = time + dt

    TAS = math.sqrt(state_b.U**2 + state_b.V**2 + state_b.W**2)
    q = 1/2* earth.rho * TAS**2

    alpha = math.atan2(state_b.W, state_b.U)
    beta = math.atan2(state_b.V, math.sqrt(state_b.U**2 + state_b.W**2))
    
    if t < 3000:
        delta_e = -3*math.pi/180
    else:
        delta_e = 0
    
    delta_a = 0

    CL = airplane.CL0 + airplane.CL_alpha * alpha
    CD = airplane.CD0 + airplane.K * CL**2 

    Cx = -CD * math.cos(alpha) + CL * math.sin(alpha)
    Cy = airplane.Cy_beta * beta # + airplane.Cy_delta_a * delta_a
    Cz = -CD * math.sin(alpha) - CL * math.cos(alpha) + airplane.Cz_delta_e * delta_e
    Cl = airplane.Cl_beta * beta # + airplane.Cl_delta_a * delta_a
    Cm = airplane.Cm0 + airplane.Cm_alpha * alpha + airplane.Cm_delta_e * delta_e
    Cn = airplane.Cn_beta * beta # + airplane.Cn_delta_a * delta_a
    
    Thrust = 20
    
    Fx_grav = -airplane.m * earth.g * math.sin(state_b.theta)
    Fy_grav =  airplane.m * earth.g * math.cos(state_b.theta) * math.sin(state_b.phi)
    Fz_grav =  airplane.m * earth.g * math.cos(state_b.theta) * math.cos(state_b.phi)

    ForceX = q*airplane.wing_area*Cx + Thrust + Fx_grav
    ForceY = q*airplane.wing_area*Cy + Fy_grav
    ForceZ = q*airplane.wing_area*Cz + Fz_grav
    MomentL = q*airplane.wing_area*airplane.wing_span*Cl
    MomentM = q*airplane.wing_area*airplane.wing_chord*Cm + Thrust*airplane.engine_offset
    MomentN = q*airplane.wing_area*airplane.wing_span*Cn

    # Linear Acceleration
    dotU = state_b.R * state_b.V - state_b.Q * state_b.W + ForceX/airplane.m
    dotV = state_b.P * state_b.W - state_b.R * state_b.U + ForceY/airplane.m
    dotW = state_b.Q * state_b.U - state_b.P * state_b.V + ForceZ/airplane.m

    # Angular Acceleration
    dotP = ((airplane.Iyy - airplane.Izz) * state_b.Q * state_b.R + MomentL)/airplane.Ixx
    dotQ = ((airplane.Izz - airplane.Ixx) * state_b.P * state_b.R + MomentM)/airplane.Iyy
    dotR = ((airplane.Iyy - airplane.Izz) * state_b.P * state_b.Q + MomentN)/airplane.Izz
    
    state_b.P += dotP * dt
    state_b.Q += dotQ * dt
    state_b.R += dotR * dt
    
    state_b.U += dotU * dt
    state_b.V += dotV * dt
    state_b.W += dotW * dt

    # Angular Speed
    dotPhi = state_b.P + math.tan(state_b.theta) * (state_b.Q * math.sin(state_b.phi) + state_b.R * math.cos(state_b.phi))
    dotTheta = state_b.Q * math.cos(state_b.phi) - state_b.R * math.sin(state_b.phi)
    dotPsi = (state_b.Q * math.sin(state_b.phi) + state_b.R * math.cos(state_b.phi)) / math.cos(state_b.theta)

    state_b.phi += dotPhi * dt
    state_b.theta += dotTheta * dt
    state_b.psi += dotPsi * dt

    Sphi, Cphi = math.sin(state_b.phi), math.cos(state_b.phi)
    Stheta, Ctheta = math.sin(state_b.theta), math.cos(state_b.theta)
    Spsi, Cpsi = math.sin(state_b.psi), math.cos(state_b.psi)

    R_b2i = [ [Ctheta*Cpsi,     Sphi*Stheta*Cpsi - Cphi*Spsi,   Cphi*Stheta*Cpsi + Sphi*Spsi],
             [Ctheta*Spsi,      Sphi*Stheta*Spsi + Cphi*Cpsi,   Cphi*Stheta*Spsi - Sphi*Cpsi],
             [-Stheta,          Sphi*Ctheta,                    Cphi*Ctheta]]

    uvw = [state_b.U, state_b.V, state_b.W]

    v_i_x, v_i_y, v_i_z = [ sum(R_b2i[i][j]*uvw[j] for j in range(3)) for i in range(3)]
    
    state_b.x += v_i_x * dt
    state_b.y += v_i_y * dt
    state_b.z -= v_i_z * dt

    energy = 1/2*airplane.m*TAS**2 + airplane.m*earth.g*state_b.z

    # Update the data for the existing line
    x_data.append(state_b.x)
    y_data.append(state_b.z)
    alpha_data.append(alpha)
    energy_data.append(energy)


    # line.set_data(x_data, y_data)

    # # Redraw the canvas
    # fig.canvas.draw()

    # # Pause to allow the plot to update in some environments
    # plt.pause(0.01) # Small pause is often sufficient for interactive use
    # plt.show()
    print(round(time,3), "s -- ", round(state_b.x,2), " -- ", round(state_b.y,2), " -- ", round(state_b.z,2), " -- ", round(alpha*180/math.pi,2), " -- ", round(math.cos(alpha),4), " -- ", round(math.sin(alpha),4))
    
fig, ax = plt.subplots()
line = ax.plot(x_data, y_data, linestyle='-')
step_size = 500
quiver_U = np.cos(np.array(alpha_data[0:-1:step_size]))*100
quiver_V = np.sin(np.array(alpha_data[0:-1:step_size]))*100
quiver_plot = ax.quiver(x_data[0:-1:step_size], y_data[0:-1:step_size], quiver_U, quiver_V, width=.001)
plt.title('Aircraft Phugoid Motion')
plt.xlabel('X-dir (m)')
plt.ylabel('Z-dir (m)')
# plt.legend()
plt.axis('equal')
plt.grid(True)

# print(alpha_data)
# print(alpha_data[0:step_size:10*step_size])
# print(quiver_U[0:10])
fig, ax = plt.subplots()
line = ax.plot(x_data, energy_data, linestyle='-')
plt.title('Aircraft Energy')
plt.xlabel('X-dir (m)')
plt.ylabel('Energy, E (J)')
# plt.legend()
# plt.axis('equal')
plt.grid(True)
plt.show()
