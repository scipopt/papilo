import re

def parse_logfile(filename1, filename2):
	results = []
	sol1 = []
	sol2 = []
	inv = []
	problem_re = re.compile(r"read problem </scratch/htc/jholly/scip/check/IP/miplib2017-benchmark/(.+?)\.mps\.gz>")
	presolver_re = re.compile(r"\(\s*([0-9]*\.?[0-9]+)s\)\s*MILP presolver", re.IGNORECASE)
	nothing_re = re.compile(r"found nothing")
	changes_re = re.compile(r"(\d+) aggregations, (\d+) fixings, (\d+) bound changes")
	propcliquenew_re = re.compile(r"Clique Probing on (\d+) Cliques with (\d+) propagations on (\d+) duplicate variables and (\d+) individual variables led to (\d+) fixings, (\d+) changed lhs/rhs, (\d+) (\d+) Bound Changes and (\d+) (\d+) Substitutions in ")
	cliquetime_re = re.compile(r"(\d+\.?\d*|\.\d+) seconds")
	propclique_re = re.compile(r"(\d+) Cliques with (\d+) probed Variables")
	propnorm_re = re.compile(r"(\d+) variables found (\d+) fixings, (\d+) Substitutions and (\d+) Boundchanges in (\d+\.?\d*|\.\d+) seconds.")
	sol1_re = re.compile(r"Primal Bound")
	sol2_re = re.compile(r" solutions")

	with open(filename1, "r") as f:
		lines1 = f.readlines()
	with open(filename2, "r") as g:
		lines2 = g.readlines()	

	i = 0
	while i < len(lines1):
		line = lines1[i]
		match_problem = problem_re.search(line)
		if match_problem:
			X = match_problem.group(1)
			i += 1
			props = 0
			probedvars = 0
			probingtime = 0
			while i < len(lines1) and not presolver_re.search(lines1[i]):
				if propcliquenew_re.search( lines1[i] ) :
					props += int( propcliquenew_re.search( lines1[i] ).group(2) ) 
					probedvars += int( propcliquenew_re.search( lines1[i] ).group(4) )
					probingtime += float( cliquetime_re.search( lines1[i+1] ).group(1) )
				if propnorm_re.search( lines1[i] ) :
					props += 2 * int( propnorm_re.search( lines1[i] ).group(1) )
					probedvars += int( propnorm_re.search( lines1[i] ).group(1) )
					probingtime += float( propnorm_re.search( lines1[i] ).group(5) )
				i += 1
			if i < len(lines1):
				match_presolver = presolver_re.search(lines1[i])
				if match_presolver:
					Y = float(match_presolver.group(1))

					if i < len(lines1) and nothing_re.search(lines1[i]):
						results.append([X, Y, 0, 0, 0, props, probedvars, probingtime])
					elif i < len(lines1):
						match_changes = changes_re.search(lines1[i])
						if match_changes:
							z, v, w = map(int, match_changes.groups())
							results.append([X, Y, v, z, w, props, probedvars, probingtime])
			while i < len(lines1) :
				if ( sol1_re.search(lines1[i]) and sol2_re.search(lines1[i]) ) :
					sol1.append(lines1[i])
					if "solving was interrupted" in lines1[i-3] :
						inv.append(0)
					else :
						inv.append(1)		
					break
				else :
					i += 1
		i += 1
	i = 0
	instance = 0
	while i < len(lines2) and instance < len(results):
		line = lines2[i]
		match_problem = problem_re.search(line)
		if match_problem and match_problem.group(1) == results[instance][0] :
			X = match_problem.group(1)
			i += 1
			props = 0
			probedvars = 0
			probingtime = 0
			propvars = 0
			while i < len(lines2) and not presolver_re.search(lines2[i]):
				if propcliquenew_re.search( lines2[i] ) :
					props += int( propcliquenew_re.search( lines2[i] ).group(2) ) 
					probedvars += int( propcliquenew_re.search( lines2[i] ).group(4) )
					probingtime += float( cliquetime_re.search( lines2[i+1] ).group(1) )
					propvars += int( propcliquenew_re.search( lines2[i] ).group(3) )
				if propnorm_re.search( lines2[i] ) :
					props += 2 * int( propnorm_re.search( lines2[i] ).group(1) )
					probedvars += int( propnorm_re.search( lines2[i] ).group(1) )
					probingtime += float( propnorm_re.search( lines2[i] ).group(5) )
					propvars += int( propnorm_re.search( lines2[i] ).group(1) )
				i += 1
			if i < len(lines2):
				match_presolver = presolver_re.search(lines2[i])
				if match_presolver:
					Y = float(match_presolver.group(1))

					if i < len(lines2) and nothing_re.search(lines2[i]) :
						results[instance] += [Y, 0, 0, 0, props, probedvars, probingtime, propvars]
						while i < len(lines2) :
							if ( sol1_re.search(lines2[i]) and sol2_re.search(lines2[i]) ) :
								sol2.append(lines2[i])
								if "solving was interrupted" in lines2[i-3] :
									inv[instance-1] == 0

								break
							else :
								i += 1
						i=0
						instance+=1
					elif i < len(lines2) :
						match_changes = changes_re.search(lines2[i])
						if match_changes:
							z, v, w = map(int, match_changes.groups())
							results[instance] += [Y, v, z, w, props, probedvars, probingtime, propvars]
							instance+=1
							while i < len(lines2) :
								if ( sol1_re.search(lines2[i]) and sol2_re.search(lines2[i]) ) :
									sol2.append(lines2[i])
									if "solving was interrupted" in lines2[i-3] :
										inv[instance-1] == 0
									break
								else :
									i += 1
							i=0

							
		i += 1
	if i == len(lines2) :
		print(results[instance])

	i = 0
	outputstring = ""
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		if len(results[i][0]) > 11  and False :
			outputstring += results[i][0][:8] + r"\dots"
		else : 
			outputstring += results[i][0]
		outputstring += " & "
		outputstring += str(results[i][1])
		outputstring += " & "
		outputstring += str(results[i][8])
		outputstring += " & "
		outputstring += str(results[i][2])
		outputstring += " & "
		outputstring += str(results[i][9])
		outputstring += " & "
		outputstring += str(results[i][3])
		outputstring += " & "
		outputstring += str(results[i][10])
		outputstring += " & "
		outputstring += str(results[i][4])
		outputstring += " & "
		outputstring += str(results[i][11])
		outputstring += " & "
		#outputstring += str( round( ( results[i][2] + results[i][3] + results[i][4] ) / results[i][5], 1 ) )
		outputstring += str(  results[i][5] )
		outputstring += " & "
		#outputstring += str( round( ( results[i][7] + results[i][8] + results[i][9] ) / results[i][10], 1 ) )
		outputstring += str( results[i][12] )
		outputstring += " & "
		outputstring += str(  round( ( results[i][2] + results[i][3] + results[i][4] ) / results[i][5], 1 ) )
		outputstring += " & "
		outputstring += str(  round( ( results[i][9] + results[i][10] + results[i][11] ) / results[i][12], 1 ) )
		outputstring += " \\\\ \n"
		i += 1
	print( outputstring )
	if sol1 == sol2 :
		print("Sols equal")
	else :
		i = 0
		while i < len(sol1) :
			if sol1[i] != sol2[i] and inv[i] == 1 :
				print("")
				print(results[i][0])
				print(sol1[i])
				print(sol2[i])
				print("")
			i += 1
	i = 0
	outstringplot = ""
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][2])
		outstringplot += "    "
		outstringplot += str(results[i][9])
		outstringplot += "\\\\ \n"
		i += 1
	print(outstringplot)
	i = 0
	outstringplot = "\nFixings:\n"
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][2])
		outstringplot += "    "
		outstringplot += str(results[i][9])
		outstringplot += "\\\\ \n"
		i += 1
	print(outstringplot)
	i = 0
	outstringplot = "\nBoundchanges:\n"
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][3])
		outstringplot += "    "
		outstringplot += str(results[i][10])
		outstringplot += "\\\\ \n"
		i += 1
	print(outstringplot)
	i = 0
	outstringplot = "\nSubs:\n"
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][4])
		outstringplot += "    "
		outstringplot += str(results[i][11])
		outstringplot += "\\\\ \n"
		i += 1
	print(outstringplot)
	i = 0
	outstringplot = "\nProbed variables per Sec Default and Probed variables per Sec Clique\n"
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][6] / results[i][7])
		outstringplot += "    "
		outstringplot += str(results[i][13] / results[i][14])
		outstringplot += " \n"
		i += 1
	print(outstringplot)
	i= 0
	outstringplot = "\nPropagated variables per Sec Default and Propagated variables per Sec Clique\n"
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][6] / results[i][7])
		outstringplot += "    "
		outstringplot += str(results[i][15] / results[i][14])
		outstringplot += " \n"
		i += 1
	print(outstringplot)
	i= 0
	outstringplot = "\nPropagations per Sec Default and Propagations per Sec Clique\n"
	while i < len(results) :
		if results[i][2] == results[i][9] and results[i][3] == results[i][10] and results[i][4] == results[i][11] and ( ( ( results[i][1] + 0.0001 ) /( results[i][8] + 0.0001 ) < 1.05 and ( results[i][8] + 0.0001 ) / (results[i][1] + 0.0001) < 1.05 ) or ( results[i][8] - results[i][1] < 0.2 and results[i][8] - results[i][1] > -0.2 ) ) :
			i += 1
			continue
		outstringplot += str(results[i][5] / results[i][7])
		outstringplot += "    "
		outstringplot += str(results[i][12] / results[i][14])
		outstringplot += " \n"
		i += 1
	print(outstringplot)
	return

parse_logfile(r"check.miplib2017_benchmark.scip.M640.default-s3.out", r"check.miplib2017_benchmark.scip.M640.cliqueab-s3.out")