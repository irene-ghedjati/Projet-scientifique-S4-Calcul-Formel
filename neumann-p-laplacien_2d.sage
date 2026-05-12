# Définition des variables

var('x y p')

# Définition des opérateurs
def grad_2d(u):
    return vector([diff(u, x), diff(u, y)])

def norme_grad_2d(u):
    g = grad_2d(u)
    return sqrt(g[0]^2 + g[1]^2)

def div_2d(V):
    return diff(V[0], x) + diff(V[1], y)

def laplacien_2d(u):
    return div_2d(grad_2d(u))

def minus_laplacien_2d(u):
    return -laplacien_2d(u)

def neumann_laplacien_2d(u):
    return minus_laplacien_2d(u) + u

def p_laplacien_2d(u, p_val):
    g = grad_2d(u)
    n_g = norme_grad_2d(u)
    return -div_2d(n_g^(p_val - 2) * g)

def neumann_p_laplacien_2d(u, p_val):
    return p_laplacien_2d(u, p_val) + abs(u)^(p_val - 2) * u

# Fabrication de la solution manufacturée

gradient_cible_x = x * (1 - x)
gradient_cible_y = y * (1 - y)
u_fab_2d = integrate(gradient_cible_x, x) + integrate(gradient_cible_y, y)

# Définition de la fonction plot

def plot_avec_titre(fonction, titre_texte, couleur='teal'):
    p = plot3d(fonction, (x, 0, 1), (y, 0, 1), 
               color=couleur, opacity=0.8, mesh=True, axes=True)
    t = text3d(titre_texte, (0.5, 0.5, 1.5), fontsize=30, color='black', fontweight='bold')
    return p + t

# Calculs de Neumann-p-Laplacien et graphique 3D de la solution manufacturée  

print(f"Expression u_fabriquée :\n{u_fab_2d}\n" + "-"*30)
g1 = plot_avec_titre(u_fab_2d, "Solution Fabriquee u", couleur='teal')
g1.save('u_fabriquee.html', viewer='threejs')
print("Génération du fichier u_fabriquee.html avec succès")

neu_lin = neumann_laplacien_2d(u_fab_2d)
print(f"Expression Neumann-Laplacien (p=2) :\n{neu_lin}\n" + "-"*30)
g4 = plot_avec_titre(neu_lin, "Neumann-Laplacien", couleur='green')
g4.save('neumann_laplacien.html', viewer='threejs')
print("Génération du fichier neumann_laplacien.html avec succès")

# Neumann-p-Laplacien pour p entre 3 et 10

for p_val in range(3, 21):            # Changer par for p_val in srange(debut, fin+1, pas): pour les nombres décimaux
    expr = neumann_p_laplacien_2d(u_fab_2d, p_val)
    print(f"Expression Neumann-p-Laplacien (p={p_val}) :\n{expr.expand()}\n" + "-"*30)
    
    # couleur aléatoire RGB
    couleur_random = (random(), random(), random())
    
    gx = plot_avec_titre(expr, f"Neumann-p-Laplacien (p={p_val})", couleur=couleur_random)
    nom_fichier = f'neumann_p_laplacien_p{p_val}.html'
    gx.save(nom_fichier, viewer='threejs')
    print(f"Génération du fichier {nom_fichier} avec succès")

# Affiche le Neumann-Laplacien
g4.show(viewer='threejs')