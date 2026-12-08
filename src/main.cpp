#include <stdio.h>
#include <math.h>
#include <string>
#include <chrono>
#include <iostream>
#include "Platform.h"
using namespace std;
using namespace std::chrono;
#include "IO.h"
#include "Errors.h"
#include "Monitor.h"
#include "ConcomitantSolution.h"
#include "PostFiles.h"
#include "Solution.h"


//Variaveis globais
Database db;
IO io;									//Criação de objeto IO para entrada e saida de dados

int main(int argc, char* argv[])
{
	_setmaxstdio(2000);
	//_CrtSetDbgFlag(_CRTDBG_ALLOC_MEM_DF | _CRTDBG_LEAK_CHECK_DF);
	Errors errors;							//Criação de objeto Errors para checar inconsistencia de dados
	bool readOK = io.ReadFile(argc,argv);	//Lê arquivo de entrada
	bool checkOK = errors.CheckErrors();	//Checa erros
	int exit_code = 0;
	if (readOK == true && checkOK == true)
	{
		db.myprintf("GIRAFFE simulation output report. Version %s.\nFile name: %s\n\n", db.version, db.file_name);
		db.PreCalc();						//Realiza pre-calculos
		//Execution time
		high_resolution_clock::time_point t1 = high_resolution_clock::now();
		//Start Monitor
		if (db.monitor_exist == true)
			db.monitor->StartMonitor();
		//Start Concomitant Solution
		if (db.concomitant_solution_exist == true)
			db.concomitant_solution->StartConcomitantSolution();
		//Solution
		if (db.solution_exist == true)
		{
			db.post_files->StartPostFiles(db.number_solutions + 1);	//solução combinada - start
			//Percorre soluções sequenciais
			bool converged = true;
			int i = 0;
			while (i < db.number_solutions && converged == true)
			{
				db.post_files->StartPostFiles(i + 1);
				db.current_solution_number = i + 1;
				converged = db.solution[i]->Solve();
				db.post_files->EndPostFiles(i + 1);
				i++;
			}
			db.post_files->EndPostFiles(db.number_solutions + 1);	//solução combinada - end
			if (converged == false)
				exit_code = 2;	//solução combinada - end
		}
		//End Monitor
		if (db.monitor_exist == true)
			db.monitor->EndMonitor();
		//End Concomitant Solution
		if (db.concomitant_solution_exist == true)
			db.concomitant_solution->EndConcomitantSolution();
		//Execution time
		high_resolution_clock::time_point t2 = high_resolution_clock::now();
		auto duration = std::chrono::duration_cast<std::chrono::microseconds>(t2 - t1).count();
		db.myprintf("\nTotal solution time:\t   %lf sec.\n", duration / 1e6);
		//Escreve arquivo de saida
		io.WriteFile();					
	}
	else
		exit_code = 1;
	cout << "\nGiraffe execution has finished.\n"; 
	if (argc <= 1)
		PauseConsole();
	return exit_code;
	
}