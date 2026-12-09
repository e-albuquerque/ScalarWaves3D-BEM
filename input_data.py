import numpy as np

def input_data():
    """
    Defines input parameters for the 3D Boundary Element Method (BEM) simulation
    (QUADTHEH - frequency domain elastodynamics for a 6m x 6m x 6m cube).

    Returns:
        dict: A dictionary containing boundary conditions, material properties, and mesh file name.
    """
    # Boundary conditions for each surface:
    # sup1 (z = 6): Upper face - Uniform normal traction p = 100 Nw/m^2; zero shear tractions
    # sup3 (z = 0): Lower face - Normal displacement constrained (uz = 0); zero shear tractions
    # sup2 (x = 0) and sup4 (x = 6): Lateral faces - Normal displacement constrained (ux = 0); zero shear tractions
    # sup5 (y = 0) and sup6 (y = 6): Lateral faces - Normal displacement constrained (uy = 0); zero shear tractions
    bound_cond = {
        'sup1': {
            'type': 1, 'value': [0.0, 0.0]
        },
        'sup3': {
            'type': 1, 'value': [0.0, 0.0]
        },
        'sup2': {
            'type': 1, 'value': [0.0, 0.0]
        },
        'sup4': {
            'type': 1, 'value': [0.0, 0.0]
        },
        'sup5': {
            'type': 0, 'value': [0.0, 0.0]
        },
        'sup6': {
            'type': 1, 'value': [50.0, 0.0]
        }
    }

    # Material properties:
    wave_velocity = 100
    file_name = 'cube'

    return {
        'bound_cond': bound_cond,
        'wave_velocity': wave_velocity,
        'file_name': file_name,
    }