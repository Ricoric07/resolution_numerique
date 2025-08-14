#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <locale.h>
#define MAX 10
#define MAX_ITER 1000
#define TOLERANCE 10^-10

// Fonction dont on cherche la racine: Methode de resolution f(x)=0
double f(double x) {
    return 3*x*x + log(x*x*x* + 1); // Exemple
}

// D�riv�e de la fonction: Methode de resolution f(x)=0: Pour Newton
double f_prime(double x) {
    return ((6*x*x*x*x + 6*x + 3*x*x)/(x*x*x + 1)) ; // D�riv�e
}

// Methode de resolution f(x)=0: Pour m�thode du point fixe
double g(double x) { // g(x) = x r�arrang�
    return x - f(x);
}

// Fonction définissant l'équation différentielle y' = f(x, y)
double z(double x, double y) {
    return x + y;  // Exemple : y' = x + y
}

// M�thode du point fixe
void point_fixe(double x0) {
    int iter = 0;
    double x = x0, x_next;
    printf("\n--- M\u00e9thode du point fixe ---\n");
    printf("Entrez le point initial: ");
    scanf("%lf", &x0);
        do {
            x_next = g(x);
            if (fabs(x_next - x) < TOLERANCE) break;
            x = x_next;
            iter++;
        } while (iter < MAX_ITER);
    printf("Point Fixe: x = %.6f, it�rations = %d\n", x, iter);
}

// M�thode du balayage
void balayage(double a, double b, double pas) {
    double x;
    printf("\n--- M\u00e9thode de balayage ---\n");
    printf("Entrez les bornes a et b et le pas pour le balayage: ");
    scanf("%lf %lf %lf", &a, &b, &pas);
    for (x = a; x <= b; x += pas) {
        if (f(x) * f(x + pas) < 0) {
            printf("Balayage: Racine approximative trouv�e dans [%.6f, %.6f]\n", x, x + pas);
        }
    }
}

// M�thode de dichotomie
void dichotomie(double a, double b) {
    int iter = 0;
    double c;
    printf("\n--- M\u00e9thode de dichotomie ---\n");
    printf("Entrez les bornes a et b: ");
    scanf("%lf %lf", &a, &b);
    while ((b - a) > TOLERANCE && iter < MAX_ITER) {
        c = (a + b) / 2;
        if (f(c) == 0.0) break;
        else if (f(c) * f(a) < 0) b = c;
        else a = c;
        iter++;
    }
    printf("Dichotomie: x = %.6f, it�rations = %d\n", c, iter);
}

// M�thode de Newton
void newton(double x0) {
    int iter = 0;
    double x = x0;
    printf("\n--- M\u00e9thode de Newton ---\n");
    printf("Entrez le point initial: ");
    scanf("%lf", &x0);
        while (fabs(f(x)) > TOLERANCE && iter < MAX_ITER) {
            x = x - f(x) / f_prime(x);
            iter++;
        }
    printf("Newton: x = %.6f, it�rations = %d\n", x, iter);
}

void gaussianElimination() {
    printf("\n--- M\u00e9thode de Gauss ---\n");
    int n, i, j, k;
    double a[MAX][MAX], x[MAX], ratio;

    printf("Entrez le nombre d'\u00e9quations: ");
    scanf("%d", &n);

    printf("Entrez les coefficients de la matrice augment\u00e9e:\n");
    for (i = 0; i < n; i++) {
        for (j = 0; j <= n; j++) {
            scanf("%lf", &a[i][j]);
        }
    }

    // Gaussian elimination
    for (i = 0; i < n - 1; i++) {
        for (j = i + 1; j < n; j++) {
            ratio = a[j][i] / a[i][i];
            for (k = 0; k <= n; k++) {
                a[j][k] -= ratio * a[i][k];
            }
        }
    }

    // Back substitution
    x[n - 1] = a[n - 1][n] / a[n - 1][n - 1];
    for (i = n - 2; i >= 0; i--) {
        x[i] = a[i][n];
        for (j = i + 1; j < n; j++) {
            x[i] -= a[i][j] * x[j];
        }
        x[i] /= a[i][i];
    }

    printf("\nLes solutions sont:\n");
    for (i = 0; i < n; i++) {
        printf("x[%d] = %.2lf\n", i + 1, x[i]);
    }
}

void gaussJordanElimination() {
    printf("\n--- M\u00e9thode de Gauss-Jordan ---\n");
    int n, i, j, k;
    double a[MAX][MAX], ratio;

    printf("Entrez le nombre d'\u00e9quations: ");
    scanf("%d", &n);

    printf("Entrez les coefficients de la matrice augment\u00e9e:\n");
    for (i = 0; i < n; i++) {
        for (j = 0; j <= n; j++) {
            scanf("%lf", &a[i][j]);
        }
    }

    // Gauss-Jordan elimination
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            if (i != j) {
                ratio = a[j][i] / a[i][i];
                for (k = 0; k <= n; k++) {
                    a[j][k] -= ratio * a[i][k];
                }
            }
        }
    }

    // Normalize diagonal elements to 1
    for (i = 0; i < n; i++) {
        for (j = n; j >= 0; j--) {
            a[i][j] /= a[i][i];
        }
    }

    printf("\nLes solutions sont:\n");
    for (i = 0; i < n; i++) {
        printf("x[%d] = %.2lf\n", i + 1, a[i][n]);
    }
}

void luDecomposition() {
    printf("\n--- M\u00e9thode LU ---\n");
    int n, i, j, k;
    double a[MAX][MAX], l[MAX][MAX], u[MAX][MAX], y[MAX], x[MAX];

    printf("Entrez le nombre d'\u00e9quations: ");
    scanf("%d", &n);

    printf("Entrez les coefficients de la matrice: \n");
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            scanf("%lf", &a[i][j]);
        }
    }

    // LU decomposition
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            if (j < i)
                l[j][i] = 0;
            else {
                l[j][i] = a[j][i];
                for (k = 0; k < i; k++) {
                    l[j][i] -= l[j][k] * u[k][i];
                }
            }
        }
        for (j = 0; j < n; j++) {
            if (j < i)
                u[i][j] = 0;
            else if (j == i)
                u[i][j] = 1;
            else {
                u[i][j] = a[i][j] / l[i][i];
                for (k = 0; k < i; k++) {
                    u[i][j] -= (l[i][k] * u[k][j]) / l[i][i];
                }
            }
        }
    }

    printf("\nMatrice L:\n");
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            printf("%.2lf\t", l[i][j]);
        }
        printf("\n");
    }

    printf("\nMatrice U:\n");
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            printf("%.2lf\t", u[i][j]);
        }
        printf("\n");
    }

    // Forward substitution to solve Ly = b
    double b[MAX];
    printf("\nEntrez les termes constants:\n");
    for (i = 0; i < n; i++) {
        scanf("%lf", &b[i]);
    }

    for (i = 0; i < n; i++) {
        y[i] = b[i];
        for (j = 0; j < i; j++) {
            y[i] -= l[i][j] * y[j];
        }
        y[i] /= l[i][i];
    }

    // Back substitution to solve Ux = y
    for (i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (j = i + 1; j < n; j++) {
            x[i] -= u[i][j] * x[j];
        }
    }

    printf("\nLes solutions sont:\n");
    for (i = 0; i < n; i++) {
        printf("x[%d] = %.2lf\n", i + 1, x[i]);
    }
}

// M�thode de Jacobi
void jacobi(double A[3][3], double B[3], double X[3]) {
    int iter = 0;
    double X_new[3];
    printf("\n--- M\u00e9thode de Jacobi ---\n");
    printf("Entrez les coefficients de la matrice A (3x3): ");
    scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf", &A[0][0], &A[0][1], &A[0][2], &A[1][0], &A[1][1], &A[1][2], &A[2][0], &A[2][1], &A[2][2]);
    printf("Entrez les termes du vecteur B: ");
    scanf("%lf %lf", &B[0], &B[1], &B[2] );
    do {
        X_new[0] = (B[0] - A[0][2] * X[1]) / A[0][0];
        X_new[1] = (B[1] - A[1][1] * X[2]) / A[1][1];
        X_new[2] = (B[2] - A[2][0]* X[0]) / A[2][2];
        if (fabs(X_new[0] - X[0]) < TOLERANCE && fabs(X_new[1] - X[1]) < TOLERANCE && fabs(X_new[2] - X[2]) < TOLERANCE) break;
        X[0] = X_new[0];
        X[1] = X_new[1];
        X[2] = X_new[2];
        iter++;
    } while (iter < MAX_ITER);
    printf("Jacobi: X = (%.2f, %.2f, %.2f), it�rations = %d\n", X[0], X[1],X[2], iter);
}

// M�thode de Gauss-Seidel
void gauss_seidel(double A[3][3], double B[3], double X[3]) {
    int iter = 0;
    double X_new[3];
    printf("\n--- M\u00e9thode de Gauss-Seidel ---\n");
    printf("Entrez les coefficients de la matrice A (2x2): ");
    scanf("%lf %lf %lf %lf %lf %lf %lf %lf %lf", &A[0][0], &A[0][1], &A[0][2], &A[1][0], &A[1][1], &A[1][2], &A[2][0], &A[2][1], &A[2][2]);
    printf("Entrez les termes du vecteur B: ");
    scanf("%lf %lf", &B[0], &B[1], &B[2] );
    do {
        X_new[0] = (B[0] - A[0][2] * X[1]) / A[0][0];
        X_new[1] = (B[1] - A[1][1] * X[2]) / A[1][1];
        X_new[2] = (B[2] - A[2][0]* X[0]) / A[2][2];
        if (fabs(X_new[0] - X[0]) < TOLERANCE && fabs(X_new[1] - X[1]) < TOLERANCE && fabs(X_new[2] - X[2]) < TOLERANCE) break;
        X[0] = X_new[0];
        X[1] = X_new[1];
        X[2] = X_new[2];
        iter++;
    } while (iter < MAX_ITER);
    printf("Gauss-Seidel: X = (%.2f, %.2f, %.2f), it�rations = %d\n", X[0], X[1], X[2], iter);
}


// D�claration des variables globales
int n = 4; // Exemple de degr�
float x[] = {2, 3, -1, 4};
float y[] = {1, -1, 2, 3};

void lagrange(){
    FILE *f = fopen("lagrange_data.txt", "w");
    if (!f) {
        perror("Erreur lors de l'ouverture du fichier lagrange_data.txt");
        return;
    }

    float num, deno;
    float I[100];
    int i, j;
    float Y;

    printf("Le polynome obtenu est :\n");
    for (j = 0; j < n; j++){
        num = 1;
        deno = 1;
        for (i = 0; i < n; i++){
            if (j != i){
                num *= x[i];
                deno *= (x[i] - x[j]);
            }
        }
        I[j] = num / deno;
        Y += I[j] * y[j];

        if (j == 0) {
            printf("(%.2f * (", deno * y[j]);
        } else {
            printf(" + (%.2f * (", deno * y[j]);
        }

        for (i = 0; i < n; i++) {
            if (i != j) {
                printf("(x - %.2f)", x[i]);
                if (i < n - 1) {
                    printf(" * ");
                }
            }
        }

        printf("))");
    }
    printf("\n");

    for (i = 0; i < n; i++) {
        fprintf(f, "%f %f\n", x[i], y[i]);
    }
    fclose(f);
        // Appeler gnuplot avec un script
    system("\"C:\\Program Files\\gnuplot\\bin\\gnuplot.exe\" script1.gnuplot");
}

void interpolation_lagrange(){
    FILE *f = fopen("int_lagr2_data.txt", "w");
    if (!f) {
        perror("Erreur lors de l'ouverture du fichier int_lagr2_data.txt");
        return;
    }

    int i, j;

    printf("\nLe polynome d'interpolation est\nf(x) = ");
    for (i = 0; i < n; i++){
        printf("%.3f", y[i]);
        for (j = 0; j <= n; j++){
            if (j != i){
                printf(" * ((x + %.3f) / %.3f)", -x[j], x[i] - x[j]);
            }
        }
        if (i < n-1) printf(" + ");
    }
    printf("\n");

    for (i = 0; i < n; i++) {
        fprintf(f, "%f %f\n", x[i], y[i]);
    }
    fclose(f);
        // Appeler gnuplot avec un script
    system("\"C:\\Program Files\\gnuplot\\bin\\gnuplot.exe\" script1.gnuplot");
}

void newton_interpolation(){
    FILE *f = fopen("newton_data.txt", "w");
    if (!f) {
        perror("Erreur lors de l'ouverture du fichier newton_data.txt");
        return;
    }

    float A[100][100];
    int i, j, k;

    for (i = 0; i <= n; i++){
        A[i][0] = y[i];
    }
    for (i = 1; i <= n; i++){
        for (j = 1; j <= i; j++){
            A[i][j] = (A[i][j-1] - A[i-1][j-1]) / (x[i] - x[i-j]);
        }
    // Appeler gnuplot avec un script
    system("\"C:\\Program Files\\gnuplot\\bin\\gnuplot.exe\" script1.gnuplot");
    }

    printf("\nMethode de newton :\n\n");
    for (i = 0; i <= n; i++){
        for (j = 0; j <= n; j++){
            printf("%.3f\t", A[i][j]);
        }
        printf("\n");
    }

    printf("\nLe polynome de collocation de Newton est :\n");
    printf("\nP(x) = %.3f", A[0][0]);
    for (i = 1; i <= n; i++){
        printf(" + %.3f", A[i][i]);
        for (j = 0; j < i; j++){
            printf(" * (x - %.3f)", x[j]);
        }
    }
    printf("\n");

    for (i = 0; i < n; i++) {
        fprintf(f, "%f %f\n", x[i], y[i]);
    }
    fclose(f);
        // Appeler gnuplot avec un script
    system("\"C:\\Program Files\\gnuplot\\bin\\gnuplot.exe\" script1.gnuplot");
}

void moindres_carres(){
    FILE *f = fopen("moindre_carre_data.txt", "w");
    if (!f) {
        perror("Erreur lors de l'ouverture du fichier moindre_carre_data.txt");
        return;
    }

    int i;
    float sum_x = 0, sum_y = 0, sum_xy = 0, sum_xx = 0;
    float a, b;

    for (i = 0; i < n; i++){
        sum_x += x[i];
        sum_y += y[i];
        sum_xy += x[i] * y[i];
        sum_xx += x[i] * x[i];
    }

    float mean_x = sum_x / n;
    float mean_y = sum_y / n;
    float ss_xy = sum_xy - (sum_x * sum_y / n);
    float ss_xx = sum_xx - (sum_x * sum_x / n);

    b = ss_xy / ss_xx;
    a = mean_y - b * mean_x;

    printf("L'�quation de la droite de r�gression lin�aire est :\n");
    printf("y = %.2f * x + %.2f\n", b, a);

    for (i = 0; i < n; i++) {
        fprintf(f, "%f %f\n", x[i], y[i]);
    }
    fclose(f);
        // Appeler gnuplot avec un script
    system("\"C:\\Program Files\\gnuplot\\bin\\gnuplot.exe\" script1.gnuplot");
}

// Méthode d'Euler
void euler(double x0, double y0, double h, int n) {
    double x = x0, y = y0;
    printf("\n--- M\u00e9thode d'Euler ---\n");
    for (int i = 0; i < n; i++) {
        y = y + h * z(x, y);
        x = x + h;
        printf("x = %.4f, y = %.4f\n", x, y);
    }
}

// Méthode de Runge-Kutta d'ordre 4
void runge_kutta(double x0, double y0, double h, int n) {
    double x = x0, y = y0;
    printf("\n--- M\u00e9thode de Runge-Kutta d'ordre 4 ---\n");
    for (int i = 0; i < n; i++) {
        double k1 = h * z(x, y);
        double k2 = h * z(x + h / 2, y + k1 / 2);
        double k3 = h * z(x + h / 2, y + k2 / 2);
        double k4 = h * z(x + h, y + k3);

        y = y + (k1 + 2 * k2 + 2 * k3 + k4) / 6;
        x = x + h;
        printf("x = %.4f, y = %.4f\n", x, y);
    }
}

void menu() {

    int choix;

    do {
        printf("\nChoisissez une cat�gorie de r�solution:\n");
        printf("1- R�solution de f(x) = 0\n");
        printf("2- R�solution de AX = B\n");
        printf("3- Interpolations\n");
        printf("4- �quations diff�rentielles(M\u00e9thode de Runge-Kutta et M\u00e9thode d'Euler\n");
        printf("5- Quitter\n");
        printf("Entrez votre choix: ");
        scanf("%d", &choix);
        printf("\t\t\t................................................\t\t\t\n");


        switch (choix) {
            case 1:
                {
            int choisi;
    while(3) {
        printf("\t\t\t................................................\t\t\t\n");
        printf("\nChoisissez une m\u00e9thode pour résoudre l'équation f(x)=0\n");
        printf("1. M\u00e9thode du point fixe\n");
        printf("2. M\u00e9thode de Newton\n");
        printf("3. M\u00e9thode de dichotomie\n");
        printf("4. M\u00e9thode de balayage\n");
        printf("5. Retour au Menu\n");
        printf("Entrez votre choix: ");
        scanf("%d", &choisi);
        printf("\t\t\t................................................\t\t\t\n");

        switch (choisi) {
            double a, b, x0, pas;
            case 1:
                point_fixe(x0);
                break;
            case 2:
                newton(x0);
                break;
            case 3:
                dichotomie(a, b);
                break;
            case 4:
                balayage(a, b, pas);
                break;
            case 5:
                menu();
            default:
                printf("\nChoix invalide, veuillez r\u00e9essayer.\n");
                continue;
            }
                continue;
            }
        }
                break;
            case 2:
                {
            int choice;

    while (1) {
        printf("\t\t\t................................................\t\t\t\n");
        printf("\nChoisissez une m\u00e9thode pour r\u00e9soudre les matrices:\n");
        printf("1. M\u00e9thode de Gauss\n");
        printf("2. M\u00e9thode de Gauss-Jordan\n");
        printf("3. M\u00e9thode LU\n");
        printf("4. M\u00e9thode de jacobi\n");
        printf("5. M\u00e9thode Gauss-Seidel\n");
        printf("6. Retour au Menu\n");
        printf("Entrez votre choix: ");
        scanf("%d", &choice);
        printf("\t\t\t................................................\t\t\t\n");

        switch (choice) {
            double A[2][2], B[2], X[2] = {0, 0};

            case 1:
                gaussianElimination();
                break;
            case 2:
                gaussJordanElimination();
                break;
            case 3:
                luDecomposition();
                break;
            case 4:
                jacobi(A, B, X);
                break;
            case 5:
                gauss_seidel(A, B, X);
            case 6:
                menu();
            default:
                printf("\nChoix invalide, veuillez r\u00e9essayer.\n");
                continue;
        }
            continue;
        }
                 }
                break;
            case 3:
                {

            int cas;
    while(2) {
        printf("\t\t\t................................................\t\t\t\n");
        printf("\nChoisissez une m\u00e9thode pour r\u00e9soudre une matrice:\n");
        printf("1. Interpolation par Lagrange\n");
        printf("2. Interpolation par Lagrange (m�thode alternative):\n");
        printf("3. Interpolation de Newton\n");
        printf("4. Interpolation des moindres carrés\n");
        printf("5. Retour au Menu\n");
        printf("Entrez votre choix: ");
        scanf("%d", &cas);
        printf("\t\t\t................................................\t\t\t\n");

        switch (cas) {
            case 1:
                lagrange();
                break;
            case 2:
                interpolation_lagrange();
                break;
            case 3:
                newton_interpolation();
            case 4:
                moindres_carres();
            case 5:
                menu();
            default:
                printf("\nChoix invalide, veuillez r\u00e9essayer.\n");

                continue;

        }
                continue;


        }
                }
                break;
            case 4:
                {
                    double x0 = 0, y0 = 1;  // Condition initiale y(0) = 1
                    double h = 0.1;  // Pas
                    int n = 10;  // Nombre d'itérations
                    euler(x0, y0, h, n);
                    runge_kutta(x0, y0, h, n);
                }
                break;
            case 5:
                printf("Fin du programme.\n");
                exit(0);
                break;
            default:
                printf("Choix invalide, veuillez entrer 1, 2, 3, 4 ou 5.\n");
        }
    } while (choix != 5);
}


int main(){
    void point_fixe(double x0);
    void balayage(double a, double b, double pas);;
    void dichotomie(double a, double b);
    void newton(double x0);

    void gaussianElimination();
    void gaussJordanElimination();
    void luDecomposition();

    void jacobi(double A[3][3], double B[3], double X[3]);
    void gauss_seidel(double A[3][3], double B[3], double X[3]);

    void lagrange();
    void interpolation_lagrange();
    void newton_interpolation();
    void moindres_carres();



    void euler(double x0, double y0, double h, int n);
    void runge_kutta(double x0, double y0, double h, int n);
    menu();
    return 0;
}
