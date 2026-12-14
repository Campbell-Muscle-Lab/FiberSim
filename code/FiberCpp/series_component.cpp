/**
 * @file    half_sarcomere.cpp
 * @brief   Source file for the half_sarcomere class
 * @author  Ken Campbell
 */

#include <cstdio>
#include <chrono>

#include "series_component.h"
#include "muscle.h"
#include "FiberSim_model.h"
#include "FiberSim_options.h"

#include "gsl_math.h"


// Constructor
series_component::series_component(
	FiberSim_model* set_p_fs_model,
	FiberSim_options* set_p_fs_options,
	muscle* set_p_parent_m)
{
	// Initialise

	// Set the pointers
	p_fs_model = set_p_fs_model;
	p_fs_options = set_p_fs_options;
	p_parent_m = set_p_parent_m;

	// Set the stiffness
	sc_k_stiff = p_fs_model->sc_k_stiff;

	// And the viscosity
	sc_eta = p_fs_model->sc_eta;

	// Set the initial length to 0
	sc_extension = 0.0;
	sc_last_extension = 0.0;

	// And the force to 0
	sc_force = 0.0;
}

// Destructor
series_component::~series_component()
{
	// Tidy up
}

// Other functions

double series_component::return_series_extension(double muscle_force, double time_step_s)
{
	//! Returns the extension of the series component for a given force
	
	// Variables
	double ext;

	// Code
	if (gsl_isnan(sc_k_stiff))
	{
		printf("Error in fs_series component: sc_k_stiff is NAN\n");
		exit(1);
	}

	if (time_step_s > 0.0)
	{
		ext = (muscle_force + ((sc_eta * sc_last_extension) / time_step_s)) /
			(sc_k_stiff + (sc_eta / time_step_s));
	}
	else
	{
		ext = (muscle_force / sc_k_stiff);
	}

	return ext;
}

double series_component::return_series_force_for_length(double test_length, double time_step_s)
{
	//! Returns the force in the series component for a given extension

	// Variables
	double elastic_force;
	double viscous_force;
	double test_force;

	// Code
	elastic_force = sc_k_stiff * test_length;

	if (time_step_s > 0)
	{
		viscous_force = sc_eta * (test_length - sc_extension) / time_step_s;
	}
	else
	{
		viscous_force = 0.0;
	}

	test_force = elastic_force + viscous_force;

	return test_force;
}

