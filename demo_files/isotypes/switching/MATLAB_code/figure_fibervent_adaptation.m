function figure_fibervent_adaptation(options)

    arguments
        options.sim_results_file_string = "../sim_data/sim_output/1/sim_output.txt"

        options.status_folder = "../sim_data/sim_output/1/status";

    end


    % Get the status files
    status_files = sort_nat(findfiles("json", options.status_folder))
    