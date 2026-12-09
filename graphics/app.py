from simulation.StarSystem import StarSystem
from simulation.Solver import SystemSolver
from simulation.Star import Star
import pygame


def startApp():
    pygame.init()
    dt =0
    screen = pygame.display.set_mode((1280, 720))
    clock = pygame.time.Clock()
    running = True
    game_time_limit = 2000

    while running and dt < game_time_limit:
        for event in pygame.event.get():
            if event.type == pygame.QUIT:
                running = False
        clock.tick(60)

    pygame.quit()
