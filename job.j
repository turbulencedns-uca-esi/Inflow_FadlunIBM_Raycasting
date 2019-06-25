# @ node = 4
# @ tasks_per_node = 32
# @ notification = never
# @ input = /dev/null
# @ output = out.$(jobid)
# @ error = err.$(jobid)
# @ wall_clock_limit = 24:00:00
# @ job_type = parallel
# @ network.MPI = sn_all,not_shared,US
# @ queue

./boutnp
