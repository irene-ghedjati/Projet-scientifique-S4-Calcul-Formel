# Définition des variables
var('x p')

# Définition des opérateurs 1D
def grad_1d(u):
    return diff(u, x)

def norme_grad_1d(u):
    # En 1D, la norme du gradient est simplement la valeur absolue de la dérivée
    return abs(diff(u, x))

def div_1d(f):
    return diff(f, x)

def laplacien_1d(u):
    return diff(u, x, 2)

def minus_laplacien_1d(u):
    return -laplacien_1d(u)

def neumann_laplacien_1d(u):
    return minus_laplacien_1d(u) + u

def p_laplacien_1d(u, p_val):
    g = grad_1d(u)
    # Formule : - [ |u'|^(p-2) * u' ]'
    return -diff(abs(g)^(p_val - 2) * g, x)

def neumann_p_laplacien_1d(u, p_val):
    return p_laplacien_1d(u, p_val) + abs(u)^(p_val - 2) * u

# Fabrication de la solution manufacturée
gradient_cible_x = x * (1 - x)
u_fab_1d = integrate(gradient_cible_x, x)

# Définition de la fonction plot 1D
def plot_avec_titre(fonction, titre_texte, couleur='teal'):
    p = plot(fonction, (x, 0, 1), color=couleur, thickness=2, axes=True, title=titre_texte)
    return p

# Calculs de Neumann-p-Laplacien et graphiques
print(f"Expression u_fabriquée :\n{u_fab_1d}\n" + "-"*30)
g1 = plot_avec_titre(u_fab_1d, "Solution Fabriquee u", couleur='teal')
g1.save('u_fabriquee.png') # En 1D, on sauvegarde généralement en image (png/pdf)
print("Génération de l'image u_fabriquee.png avec succès")

neu_lin = neumann_laplacien_1d(u_fab_1d)
print(f"Expression Neumann-Laplacien (p=2) :\n{neu_lin}\n" + "-"*30)
g4 = plot_avec_titre(neu_lin, "Neumann-Laplacien", couleur='green')
g4.save('neumann_laplacien.png')
print("Génération de l'image neumann_laplacien.png avec succès")

# Neumann-p-Laplacien pour p entre 3 et 20
for p_val in range(3, 21):                               # Changer par for p_val in srange(debut, fin+1, pas): pour les nombres décimaux
    expr = neumann_p_laplacien_1d(u_fab_1d, p_val)
    print(f"Expression Neumann-p-Laplacien (p={p_val}) :\n{expr.expand()}\n" + "-"*30)
    
    couleur_random = (random(), random(), random())
    gx = plot_avec_titre(expr, f"Neumann-p-Laplacien (p={p_val})", couleur=couleur_random)
    nom_fichier = f'neumann_p_laplacien_p{p_val}.png'
    gx.save(nom_fichier)
    print(f"Génération de l'image {nom_fichier} avec succès")

# Affiche le Neumann-Laplacien
g4.show()