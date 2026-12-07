#pragma once
#include "Matrix.h"

class MatrixFloat
{
public:
	//Constructors and Destrutor
	MatrixFloat(void);													//Construtor Padrão
	MatrixFloat(long lines);											//Construtor de matriz coluna
	MatrixFloat(long lines, long columns);								//Construtor Parametrico
	MatrixFloat(const MatrixFloat &copied);									//Construtor de cópia
	~MatrixFloat(void);													//Destrutor Padrão

	//Gets and Sets
	long getLines() const;												//Retorna o numero de linhas da matriz
	long getColumns() const;												//Retorna o numero de colunas da matriz 

	void setLines(long value);										//Define o numero de linhas da matriz 
	void setColumns(long value);									//Define o numero de colunas da matriz 
	float* getMatrix() const;												//Retorna o endereço de uma matriz
	
	//General Functions
	void print();													//Imprime a matriz no console
	void fprint(char* s);											//Imprime a matriz em um arquivo de texto, cujo nome esta no char s
	bool alloc();													//Aloca a matriz
	bool flush();													//Libera a memória ocupada pela matriz
	void clear();													//Zera a matriz, mantando as dimensões atuais

	
	float &operator() (long line, long column) const;						//Retorno do valor na posição especificada
	MatrixFloat &operator = (MatrixFloat const &matrix1);			//Operador de Atribuição
	MatrixFloat &operator = (Matrix const &matrix1);				//Operador de Atribuição 2

	///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
	float*  m_matrix;												//Matriz unidimensional
	long     m_lines;												//Numero de linhas
	long     m_columns;												//Numero de colunas
	long	 m_alloced_lines;										//Numero de linhas atualmente alocadas
	bool	 m_lines_deleted;										//Flag que indica se as linhas foram desalocadas				
};

MatrixFloat operator + (const MatrixFloat &matrix1, const MatrixFloat &matrix2);				//Operador Soma
MatrixFloat operator + (const Matrix &matrix1, const MatrixFloat &matrix2);						//Operador Soma
MatrixFloat operator - (const MatrixFloat &matrix1, const MatrixFloat &matrix2);				//Operador Subtração
MatrixFloat operator * (const MatrixFloat &matrix1, const MatrixFloat &matrix2);				//Operador Multiplicacao de matrizes
MatrixFloat operator * (const Matrix &matrix1, const MatrixFloat &matrix2);				//Operador Multiplicacao de matrizes
MatrixFloat operator * (float escalar, const MatrixFloat &matrix1);				//Operador Multiplicacao por escalar
MatrixFloat operator * (const MatrixFloat &matrix1, float escalar);				//Operador Multiplicacao por escalar
bool operator == (const MatrixFloat &matrix1, const MatrixFloat &matrix2);				//Verificação de igualdade
bool operator != (const MatrixFloat &matrix1, const MatrixFloat &matrix2);				//Verificação de inegualdade
float dot(const MatrixFloat &matrix1, const MatrixFloat &matrix2);						//Produto escalar entre dois vetores
double dot(const MatrixFloat &matrix1, const Matrix &matrix2);							//Produto escalar entre dois vetores
MatrixFloat cross(const MatrixFloat &matrix1, const MatrixFloat &matrix2);						//Operador produto vetorial entre duas matrizes
MatrixFloat dyadic(const MatrixFloat &matrix1, const MatrixFloat &matrix2);					//Operador produto vetorial entre duas matrizes
MatrixFloat skew(const MatrixFloat &matrix1);										//Operador skew de um vetor
MatrixFloat axial(const MatrixFloat &matrix1);										//Operador axial de um vetor

float norm(const MatrixFloat &matrix1);										//Retorna a norma de um vetor
MatrixFloat transp(const MatrixFloat &matrix1);								//Retorna a transposta de uma matriz
void zeros(MatrixFloat* matrix1);										//Zera a matriz
