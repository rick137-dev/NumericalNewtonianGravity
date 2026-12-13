from queue import Empty, Queue
from math import floor, log10
from threading import Thread

import numpy as np
import pygame
from pygame._sdl2 import Renderer, Texture, Window

from simulation.Star import Star
from simulation.StarSystem import StarSystem


WINDOW_SIZE = (960, 600)
STEP_SIZE = 0.02
MIN_DURATION = 1
MAX_DURATION = 200
PLAYBACK_SPEED = 5
MAX_RADIUS = 24
FIELDS = ("Mass", "X", "Y", "VX", "VY")
FIELD_X = (188, 336, 484, 632, 780)
ROW_TOP = 150
ROW_HEIGHT = 46
VISIBLE_ROWS = 8

BACKGROUND = (15, 21, 33)
PANEL = (28, 38, 55)
TEXT = (235, 241, 250)
MUTED = (167, 182, 203)
ACCENT = (120, 209, 250)
ERROR = (255, 164, 151)
GRID_LINE = (30, 43, 62)
GRID_AXIS = (57, 78, 105)
STAR_COLORS = ((120, 209, 250), (255, 198, 117), (193, 169, 255), (129, 224, 185))
METHOD_OPTIONS = (
    ("Euler", "Euler", pygame.Rect(430, 30, 82, 36)),
    ("Midpoint", "Midpoint", pygame.Rect(520, 30, 102, 36)),
    ("VelocityVerlet", "Velocity Verlet", pygame.Rect(630, 30, 142, 36)),
    ("RKScipy", "SciPy RK45", pygame.Rect(780, 30, 142, 36)),
)

ADD_BUTTON = pygame.Rect(38, 542, 46, 36)
GENERATE_BUTTON = pygame.Rect(710, 542, 212, 36)
DURATION_SLIDER = pygame.Rect(622, 78, 290, 28)
PAUSE_BUTTON = pygame.Rect(38, 542, 98, 36)
REPLAY_BUTTON = pygame.Rect(146, 542, 98, 36)
VIEW = pygame.Rect(0, 0, 960, 520)


def drawText(surface, font, value, position, color=TEXT):
    surface.blit(font.render(value, True, color), position)


def drawButton(surface, font, rect, label, active=True):
    pygame.draw.rect(surface, ACCENT if active else PANEL, rect, border_radius=6)
    text = font.render(label, True, BACKGROUND if active else MUTED)
    surface.blit(text, text.get_rect(center=rect.center))


def present(surface, renderer):
    Texture.from_surface(renderer, surface).draw()
    renderer.present()


def fieldRect(row, column):
    return pygame.Rect(FIELD_X[column], ROW_TOP + row*ROW_HEIGHT, 132, 36)


def makeSystem(rows):
    system = StarSystem(distance_epsilon=0.1)
    for index, row in enumerate(rows, start=1):
        try:
            values = np.array([float(value) for value in row])
        except ValueError:
            raise ValueError(f"Enter a number in every field for star {index}.") from None
        if not np.all(np.isfinite(values)) or values[0] <= 0:
            raise ValueError(f"Star {index} needs finite values and a positive mass.")
        mass, x, y, vx, vy = values
        system.addStar(Star([x, y], [vx, vy], mass))
    return system


def calculatePlayback(system, method, duration, results):
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            result = system.calculateTrajectories(STEP_SIZE, duration, method)
            if method == "RKScipy":
                if not result.success:
                    results.put((None, "SciPy RK45 could not complete the simulation."))
                    return
                times, states = result.t, result.y.T
            else:
                times, states = result
            count = system.getStarCount()
            positions = np.asarray(states)[:, :2*count].reshape(-1, count, 2)
            masses = np.array([star.getMass() for star in system.getStars()])
            weights = masses / masses.max()
            weights /= weights.sum()
            centers = np.sum(positions * weights[None, :, None], axis=1)
            offsets = positions - centers[:, None, :]
            radii = [round(min(MAX_RADIUS, max(2, 5*mass))) for mass in masses.tolist()]

        results.put((Playback(times, offsets, radii), ""))
    except (ArithmeticError, ValueError):
        results.put((None, "Simulation exceeded the numeric range. Try smaller values."))


class Playback:
    def __init__(self, times, offsets, radii):
        self.times = times
        self.offsets = offsets
        self.radii = radii
        self.reset()

    def reset(self):
        self.time = 0
        self.scale = 45
        self.paused = False

    def advance(self, elapsed):
        if not self.paused:
            self.time = min(self.time + elapsed*PLAYBACK_SPEED, self.times[-1])

    def screenPositions(self):
        next_index = np.searchsorted(self.times, self.time, side="right")
        if next_index == len(self.times):
            offsets = self.offsets[-1]
        else:
            index = next_index - 1
            fraction = (self.time - self.times[index]) / (self.times[next_index] - self.times[index])
            offsets = (1 - fraction)*self.offsets[index] + fraction*self.offsets[next_index]

        # Leave room for the largest star and keep the center of mass fixed.
        for axis, half_size in enumerate((VIEW.width/2, VIEW.height/2)):
            extent = np.max(np.abs(offsets[:, axis]))
            available = half_size - MAX_RADIUS - 12
            if extent > available / self.scale:
                self.scale = available / extent

        positions = offsets * (self.scale, -self.scale) + VIEW.center
        return np.rint(positions).astype(int)

    def draw(self, surface, font):
        surface.fill(BACKGROUND)
        positions = self.screenPositions()
        grid_step = self.drawGrid(surface)
        for index, (position, radius) in enumerate(zip(positions, self.radii)):
            pygame.draw.circle(surface, STAR_COLORS[index % len(STAR_COLORS)], position, radius)

        pygame.draw.rect(surface, PANEL, (0, VIEW.bottom, WINDOW_SIZE[0], WINDOW_SIZE[1] - VIEW.bottom))
        drawButton(surface, font, PAUSE_BUTTON, "Resume" if self.paused else "Pause")
        drawButton(surface, font, REPLAY_BUTTON, "Replay")
        drawText(surface, font, f"Time {self.time:.1f} / {self.times[-1]:g}", (270, 550))
        drawText(surface, font, f"Grid spacing: {grid_step:g} units", (710, 550), MUTED)

    def drawGrid(self, surface):
        # Widen the grid intervals in world units as the camera zooms out.
        target_step = 56 / self.scale
        decade = 10.0**floor(log10(target_step))
        grid_step = next(multiplier*decade for multiplier in (1, 2, 5, 10)
                         if multiplier >= target_step/decade)
        spacing = grid_step*self.scale

        for offset in range(1, floor(VIEW.width/2 / spacing) + 1):
            distance = round(offset*spacing)
            for x in (VIEW.centerx - distance, VIEW.centerx + distance):
                pygame.draw.line(surface, GRID_LINE, (x, VIEW.top), (x, VIEW.bottom - 1))
        for offset in range(1, floor(VIEW.height/2 / spacing) + 1):
            distance = round(offset*spacing)
            for y in (VIEW.centery - distance, VIEW.centery + distance):
                pygame.draw.line(surface, GRID_LINE, (VIEW.left, y), (VIEW.right - 1, y))
        pygame.draw.line(surface, GRID_AXIS, (VIEW.centerx, VIEW.top), (VIEW.centerx, VIEW.bottom - 1))
        pygame.draw.line(surface, GRID_AXIS, (VIEW.left, VIEW.centery), (VIEW.right - 1, VIEW.centery))
        return grid_step


def durationAt(x):
    fraction = (x - DURATION_SLIDER.left) / DURATION_SLIDER.width
    fraction = min(1, max(0, fraction))
    return MIN_DURATION + round(fraction*(MAX_DURATION - MIN_DURATION))


def drawEditor(surface, font, title_font, rows, scroll, selected, status, busy, method, duration):
    surface.fill(BACKGROUND)
    drawText(surface, title_font, "Newtonian Gravity", (38, 28))
    for option, label, rect in METHOD_OPTIONS:
        drawButton(surface, font, rect, label, option == method)
    drawText(surface, font, "Set each star's mass, position, and velocity.", (40, 82), MUTED)
    drawText(surface, font, f"Duration: {duration} units", (430, 82), MUTED)
    left, right, y = DURATION_SLIDER.left, DURATION_SLIDER.right, DURATION_SLIDER.centery
    fraction = (duration - MIN_DURATION) / (MAX_DURATION - MIN_DURATION)
    thumb_x = left + round(fraction*DURATION_SLIDER.width)
    pygame.draw.line(surface, GRID_AXIS, (left, y), (right, y), width=4)
    pygame.draw.line(surface, MUTED if busy else ACCENT, (left, y), (thumb_x, y), width=4)
    pygame.draw.circle(surface, MUTED if busy else ACCENT, (thumb_x, y), 8)
    for index, label in enumerate(FIELDS):
        drawText(surface, font, label, (FIELD_X[index] + 10, 118), MUTED)

    for visible_row, row in enumerate(rows[scroll:scroll + VISIBLE_ROWS]):
        index = scroll + visible_row
        drawText(surface, font, f"Star {index + 1}", (40, ROW_TOP + visible_row*ROW_HEIGHT + 8))
        for column, value in enumerate(row):
            rect = fieldRect(visible_row, column)
            pygame.draw.rect(surface, PANEL, rect, border_radius=5)
            if selected == (index, column):
                pygame.draw.rect(surface, ACCENT, rect, width=2, border_radius=5)
            surface.set_clip(rect.inflate(-14, -4))
            drawText(surface, font, value, (rect.x + 8, rect.y + 7))
            surface.set_clip(None)

    if not rows:
        drawText(surface, font, "Press + to add a star.", (40, 160), MUTED)
    elif len(rows) > VISIBLE_ROWS:
        drawText(surface, font, f"Stars {scroll + 1}–{min(scroll + VISIBLE_ROWS, len(rows))} of {len(rows)} · Scroll to browse",
                 (40, 522), MUTED)

    drawButton(surface, font, ADD_BUTTON, "+", not busy)
    drawButton(surface, font, GENERATE_BUTTON, "Generate Simulation", bool(rows) and not busy)
    drawText(surface, font, status, (101, 550), MUTED if busy else ERROR)


def startApp():
    pygame.init()
    editor = Window("Newtonian Gravity · Star Editor", size=WINDOW_SIZE)
    renderer = Renderer(editor)
    surface = pygame.Surface(WINDOW_SIZE)
    font = pygame.font.Font(None, 24)
    title_font = pygame.font.Font(None, 44)
    clock = pygame.time.Clock()
    rows = []
    selected = None
    replace_text = False
    scroll = 0
    status = ""
    method = "VelocityVerlet"
    duration = MAX_DURATION
    dragging_duration = False
    busy = False
    results = Queue()
    playback = None
    playback_window = None
    playback_renderer = None
    running = True

    try:
        while running:
            elapsed = clock.tick(60) / 1000
            if busy:
                try:
                    playback, status = results.get_nowait()
                except Empty:
                    pass
                else:
                    busy = False
                    if playback is not None:
                        name = next(label for option, label, _ in METHOD_OPTIONS if option == method)
                        playback_window = Window(f"Newtonian Gravity · {name}", size=WINDOW_SIZE)
                        playback_renderer = Renderer(playback_window)
                        playback_window.focus()

            for event in pygame.event.get():
                event_window = getattr(event, "window", None)
                if event.type == pygame.QUIT or (
                    event.type == pygame.WINDOWCLOSE and event_window == editor
                ):
                    running = False
                    break

                if playback_window is not None and event_window == playback_window:
                    if event.type == pygame.WINDOWCLOSE or (
                        event.type == pygame.KEYDOWN and event.key == pygame.K_ESCAPE
                    ):
                        playback_renderer = None
                        playback_window.destroy()
                        playback_window = None
                        playback = None
                        editor.focus()
                    elif event.type == pygame.KEYDOWN and event.key == pygame.K_SPACE:
                        playback.paused = not playback.paused
                    elif event.type == pygame.MOUSEBUTTONDOWN and event.button == 1:
                        if PAUSE_BUTTON.collidepoint(event.pos):
                            playback.paused = not playback.paused
                        elif REPLAY_BUTTON.collidepoint(event.pos):
                            playback.reset()
                    continue

                if busy:
                    continue
                if event.type == pygame.WINDOWFOCUSLOST:
                    dragging_duration = False
                elif event.type == pygame.MOUSEBUTTONUP and event.button == 1:
                    dragging_duration = False
                elif event.type == pygame.MOUSEMOTION and dragging_duration:
                    duration = durationAt(event.pos[0])
                elif event.type == pygame.MOUSEWHEEL:
                    scroll = max(0, min(len(rows) - VISIBLE_ROWS, scroll - event.y))
                    selected = None
                elif event.type == pygame.MOUSEBUTTONDOWN and event.button == 1:
                    selected = None
                    status = ""
                    for option, _, rect in METHOD_OPTIONS:
                        if rect.collidepoint(event.pos):
                            method = option
                            break
                    if DURATION_SLIDER.inflate(16, 0).collidepoint(event.pos):
                        dragging_duration = True
                        duration = durationAt(event.pos[0])
                    elif ADD_BUTTON.collidepoint(event.pos):
                        rows.append(["1", "0", "0", "0", "0"])
                        scroll = max(0, len(rows) - VISIBLE_ROWS)
                        selected = (len(rows) - 1, 0)
                    elif GENERATE_BUTTON.collidepoint(event.pos) and rows:
                        try:
                            system = makeSystem(rows)
                        except ValueError as error:
                            status = str(error)
                        else:
                            if playback_window is not None:
                                playback_renderer = None
                                playback_window.destroy()
                                playback_window = None
                                playback = None
                            busy = True
                            status = "Calculating trajectories…"
                            Thread(target=calculatePlayback, args=(system, method, duration, results), daemon=True).start()
                    else:
                        for visible_row in range(min(VISIBLE_ROWS, len(rows) - scroll)):
                            for column in range(len(FIELDS)):
                                if fieldRect(visible_row, column).collidepoint(event.pos):
                                    selected = (scroll + visible_row, column)
                    replace_text = selected is not None
                elif event.type == pygame.KEYDOWN and selected is not None:
                    row, column = selected
                    if event.key in (pygame.K_ESCAPE, pygame.K_RETURN):
                        selected = None
                    elif event.key == pygame.K_TAB:
                        direction = -1 if event.mod & pygame.KMOD_SHIFT else 1
                        index = (row*len(FIELDS) + column + direction) % (len(rows)*len(FIELDS))
                        selected = divmod(index, len(FIELDS))
                        scroll = min(max(scroll, selected[0] - VISIBLE_ROWS + 1), selected[0])
                        replace_text = True
                    elif event.key == pygame.K_a and event.mod & pygame.KMOD_CTRL:
                        replace_text = True
                    elif event.key == pygame.K_BACKSPACE:
                        rows[row][column] = "" if replace_text else rows[row][column][:-1]
                        replace_text = False
                    elif event.unicode and event.unicode in "0123456789.+-eE":
                        if replace_text:
                            rows[row][column] = ""
                        rows[row][column] += event.unicode
                        replace_text = False

            if not running:
                break
            drawEditor(surface, font, title_font, rows, scroll, selected, status, busy, method, duration)
            present(surface, renderer)
            if playback is not None:
                playback.advance(elapsed)
                playback.draw(surface, font)
                present(surface, playback_renderer)
    finally:
        if playback_window is not None:
            playback_renderer = None
            playback_window.destroy()
        renderer = None
        editor.destroy()
        pygame.quit()
