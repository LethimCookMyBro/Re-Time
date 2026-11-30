import { useEffect, useRef, useState } from 'react'
import * as THREE from 'three'
import { OrbitControls } from 'three/addons/controls/OrbitControls.js'

type SpatialProps = {
  L: number
  exit: number
  arrival: number
  budget: number
  parkedRoute: boolean
  phase: number
  mode: 'spacetime' | 'throat'
  compactness: number
  radius: number
}

type Model = { group: THREE.Group; fit: number; pulse: (phase: number) => void }
type Viewer = {
  setModel: (model: Model, mode: SpatialProps['mode']) => void
  setPhase: (phase: number) => void
}

const v = (x: number, y: number, z = 0) => new THREE.Vector3(x, y, z)
const p = {
  sky: 0x08101d,
  grid: 0x334d69,
  axes: 0x8ba6c4,
  null: 0x58b6ff,
  identification: 0xa58bff,
  exterior: 0x75f4d2,
  arrival: 0xffd18a,
  invalid: 0x9da9b8,
  light: 0xf4feff,
}

function path(group: THREE.Group, points: THREE.Vector3[], color: number, opacity = 1, dashed = false) {
  const geometry = new THREE.BufferGeometry().setFromPoints(points)
  const settings = { color, opacity, transparent: opacity < 1, depthWrite: opacity === 1 }
  const material = dashed
    ? new THREE.LineDashedMaterial({ ...settings, dashSize: 0.16, gapSize: 0.095 })
    : new THREE.LineBasicMaterial(settings)
  const line = new THREE.Line(geometry, material)
  if (dashed) line.computeLineDistances()
  group.add(line)
  return line
}

function dot(group: THREE.Group, at: THREE.Vector3, color: number, size = 0.095) {
  const mesh = new THREE.Mesh(new THREE.SphereGeometry(size, 16, 10), new THREE.MeshBasicMaterial({ color }))
  mesh.position.copy(at)
  group.add(mesh)
  return mesh
}

function solidLeg(group: THREE.Group, from: THREE.Vector3, to: THREE.Vector3, color: number, width: number, arrow = false) {
  const delta = to.clone().sub(from)
  const length = delta.length()
  if (length < 1e-7) return
  const direction = delta.normalize()
  const up = v(0, 1)
  const material = new THREE.MeshBasicMaterial({ color })
  const trunk = new THREE.Mesh(new THREE.CylinderGeometry(width, width, length, 8), material)
  trunk.position.copy(from).lerp(to, 0.5)
  trunk.quaternion.setFromUnitVectors(up, direction)
  group.add(trunk)
  if (arrow) {
    const head = new THREE.Mesh(new THREE.ConeGeometry(width * 4.5, width * 14, 12), material)
    head.position.copy(from).lerp(to, 0.65)
    head.quaternion.copy(trunk.quaternion)
    group.add(head)
  }
}

function ring(center: THREE.Vector3, radius: number, height: number, count = 72) {
  return Array.from({ length: count + 1 }, (_, i) => {
    const angle = (i / count) * 2 * Math.PI
    return v(center.x + radius * Math.cos(angle), height, center.z + radius * Math.sin(angle))
  })
}

function lightCone(group: THREE.Group, apex: THREE.Vector3, r: number) {
  // Natural units: shown with a single scale for x, transverse y, and ct.
  // The generators obey |ct - ct_apex| = sqrt((x - x_apex)^2 + (y - y_apex)^2).
  for (const dir of [-1, 1]) {
    const cone = new THREE.Mesh(
      new THREE.ConeGeometry(r, r, 56, 1, true),
      new THREE.MeshBasicMaterial({
        color: p.null,
        transparent: true,
        opacity: dir === 1 ? 0.13 : 0.075,
        side: THREE.DoubleSide,
        depthWrite: false,
      }),
    )
    cone.position.copy(apex).add(v(0, (dir * r) / 2))
    if (dir === 1) cone.rotation.z = Math.PI
    group.add(cone)
    for (const fraction of [1 / 3, 2 / 3, 1]) {
      path(group, ring(apex, r * fraction, apex.y + dir * r * fraction), p.null, fraction === 1 ? 0.6 : 0.28)
    }
    for (let i = 0; i < 12; i++) {
      const theta = (i / 12) * Math.PI * 2
      path(group, [apex, apex.clone().add(v(r * Math.cos(theta), dir * r, r * Math.sin(theta)))], p.null, 0.36)
    }
  }
}

function spacetimeModel({ L, exit, arrival, budget, parkedRoute }: Pick<SpatialProps, 'L' | 'exit' | 'arrival' | 'budget' | 'parkedRoute'>): Model {
  const group = new THREE.Group()
  const unit = 5.3 / Math.max(Math.abs(L), Math.abs(exit), Math.abs(arrival), 1)
  const A = v(0, 0)
  const B = v(L * unit, exit * unit)
  const returned = v(0, arrival * unit)

  // B's cone represents the ordinary exterior Minkowski patch after the throat exit.
  // No moving-mouth worldline is reconstructed from an endpoint alone.
  const radius = 2.3
  lightCone(group, B, radius)

  const bottom = Math.min(0, B.y - radius, parkedRoute ? returned.y : 0) - 0.28
  const top = Math.max(0, B.y + radius, parkedRoute ? returned.y : 0) + 0.33
  const grid = new THREE.GridHelper(12, 24, p.axes, p.grid)
  grid.position.set(B.x / 2, 0, 0)
  grid.material.transparent = true
  grid.material.opacity = 0.48
  group.add(grid)

  path(group, [v(-0.85, 0), v(B.x + radius + 0.28, 0)], p.axes, 0.7)
  path(group, [v(0, 0, -3.5), v(0, 0, 3.5)], p.axes, 0.7)
  path(group, [v(0, bottom), v(0, top)], p.axes, 0.83)
  if (parkedRoute) path(group, [v(B.x, B.y), v(B.x, top)], p.axes, 0.73)

  // A curved dashed connector stands for the stipulated throat pairing, not a
  // traveler trajectory in the exterior coordinates (nor a solved geometry).
  const bow = v(B.x / 2, B.y / 2, -1.38)
  path(group, new THREE.QuadraticBezierCurve3(A, bow, B).getPoints(50), p.identification, 1, true)
  dot(group, A, p.light)
  dot(group, B, p.identification)

  if (parkedRoute) {
    // The exterior return is a literal straight segment from B(exit) to A(arrival).
    solidLeg(group, B, returned, p.exterior, 0.027, true)
    if (budget > 0 && arrival < 0) solidLeg(group, returned, A, p.arrival, 0.018, true)
    dot(group, returned, budget > 0 ? p.arrival : p.invalid)
  }

  const probe = dot(group, B, p.light, 0.062)
  const pulse = (phase: number) => {
    // Shared 2D playback: [0,.28] pairing, [.28,.77] exterior, [.77,1] wait.
    // Do not animate a traveler through the illustrative dashed connector.
    const exitPhase = 0.28
    const arrivalPhase = 0.77
    const waits = parkedRoute && budget > 1e-8 && arrival < 0
    probe.visible = parkedRoute && phase >= exitPhase && phase < 1 && (waits || phase < arrivalPhase)
    if (!probe.visible) return
    if (phase < arrivalPhase) {
      probe.position.copy(B).lerp(returned, (phase - exitPhase) / (arrivalPhase - exitPhase))
    } else {
      probe.position.copy(returned).lerp(A, (phase - arrivalPhase) / (1 - arrivalPhase))
    }
  }
  const center = v(B.x / 2, (bottom + top) / 2)
  group.position.copy(center).negate()
  return { group, fit: Math.max(6.3, (top - bottom) * 0.73), pulse }
}

function throatModel(radius: number, compactness: number): Model {
  const group = new THREE.Group()
  const a = Number.isFinite(radius) && radius > 0 ? radius : 1
  if (!Number.isFinite(compactness) || compactness < 0 || compactness >= 0.5) {
    return { group, fit: 4.8, pulse: () => {} }
  }
  const M = compactness * a

  // Equatorial, constant-Schwarzschild-time cut-and-paste slice, a > 2M.
  // From dl² = dr²/(1 - 2M/r) + r² dφ² = (1 + z'²)dr² + r² dφ²,
  // z'=±sqrt(2M/(r-2M)); integrate and subtract its value at r=a.
  // This is an isometric embedding of a spatial 2-surface, not a spacetime trajectory.
  // See Poisson & Visser (1995), https://doi.org/10.1103/PhysRevD.52.7318.
  const zOf = (r: number) => 2 * Math.sqrt(2 * M) * (Math.sqrt(r - 2 * M) - Math.sqrt(a - 2 * M))
  const rim = 3.25 * a
  // One common embedding scale for r and z. Retain a fixed visual reference so
  // changing a changes the plotted size without distorting the embedding shape.
  const scale = 1 / Math.max(2, Math.sqrt(a))
  const radialSamples = 36
  const rows = Array.from({ length: radialSamples + 1 }, (_, i) => {
    const t = i / radialSamples
    const r = THREE.MathUtils.lerp(a, rim, t * t)
    return [r * scale, zOf(r) * scale] as const
  })
  for (const sign of [-1, 1]) {
    const profile = rows.map(([r, z]) => new THREE.Vector2(r, sign * z))
    const surface = new THREE.Mesh(
      new THREE.LatheGeometry(profile, 80),
      new THREE.MeshBasicMaterial({
        color: sign === 1 ? 0x5277eb : 0x9267ed,
        side: THREE.DoubleSide,
        transparent: true,
        opacity: 0.20,
        depthWrite: false,
        polygonOffset: true,
        polygonOffsetFactor: 1,
        polygonOffsetUnits: 1,
      }),
    )
    group.add(surface)
    for (let i = 4; i <= radialSamples; i += 4) {
      const [r, z] = rows[i]
      path(group, ring(v(0, 0), r, sign * z), sign === 1 ? p.null : p.identification, i === radialSamples ? 0.9 : 0.48)
    }
    for (let i = 0; i < 24; i++) {
      const theta = (i / 24) * Math.PI * 2
      path(group, rows.map(([r, z]) => v(r * Math.cos(theta), sign * z, r * Math.sin(theta))), sign === 1 ? p.null : p.identification, 0.52)
    }
  }
  path(group, ring(v(0, 0), a * scale, 0, 100), p.arrival)
  const axis = zOf(rim) * scale + 0.5
  path(group, [v(0, -axis), v(0, axis)], p.axes, 0.75, true)
  return { group, fit: Math.max(3.8, 1.24 * Math.hypot(rim * scale, zOf(rim) * scale)), pulse: () => {} }
}

function disposeModel(group: THREE.Group) {
  const geometries = new Set<THREE.BufferGeometry>()
  const materials = new Set<THREE.Material>()
  group.traverse(item => {
    if (!(item instanceof THREE.Mesh || item instanceof THREE.Line)) return
    geometries.add(item.geometry)
    for (const material of Array.isArray(item.material) ? item.material : [item.material]) materials.add(material)
  })
  geometries.forEach(geometry => geometry.dispose())
  materials.forEach(material => material.dispose())
}

export default function SpatialView({ L, exit, arrival, budget, parkedRoute, phase, mode, compactness, radius }: SpatialProps) {
  const host = useRef<HTMLElement | null>(null)
  const viewer = useRef<Viewer | null>(null)
  const phaseValue = useRef(phase)
  const [unavailable, setUnavailable] = useState(false)
  const [canvas, setCanvas] = useState<HTMLCanvasElement | null>(null)
  const physicalThroat = Number.isFinite(compactness) && compactness >= 0 && compactness < 0.5
  const sceneLabel = mode === 'throat'
    ? 'Three-dimensional spatial embedding of the shell throat, not a spacetime diagram.'
    : parkedRoute
      ? 'Three-dimensional Minkowski light cone and the modeled parked-mouth return.'
      : 'Three-dimensional Minkowski light cone. No parked-mouth exterior return is plotted.'

  useEffect(() => {
    const element = host.current
    if (!element) return
    // A fresh canvas per mount also prevents a stale lost context on Strict Mode replay.
    const node = document.createElement('canvas')
    let renderer: THREE.WebGLRenderer
    try {
      renderer = new THREE.WebGLRenderer({
        canvas: node,
        antialias: true,
        powerPreference: 'low-power',
        failIfMajorPerformanceCaveat: false, // allow Chromium software WebGL 2
      })
    } catch {
      setUnavailable(true)
      return
    }
    setUnavailable(false)
    node.dataset.testid = 'spatial-canvas'
    node.style.position = 'absolute'
    node.style.inset = '0'
    node.style.width = '100%'
    node.style.height = '100%'
    node.style.display = 'block'
    node.tabIndex = 0
    node.setAttribute('role', 'img')
    element.prepend(node)
    setCanvas(node)
    renderer.setClearColor(p.sky)
    renderer.setPixelRatio(Math.min(1.75, window.devicePixelRatio || 1))

    const scene = new THREE.Scene()
    const camera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.1, 100)
    const controls = new OrbitControls(camera, node)
    controls.enableDamping = false
    controls.enablePan = true
    controls.minZoom = 0.55
    controls.maxZoom = 4
    controls.minPolarAngle = 0.12
    controls.maxPolarAngle = Math.PI - 0.12
    let model: Model | null = null
    let currentMode: SpatialProps['mode'] | null = null
    let lost = false
    let frame = 0

    function render() {
      if (lost || frame) return
      frame = window.requestAnimationFrame(() => {
        frame = 0
        if (!lost) renderer.render(scene, camera)
      })
    }
    function resize() {
      if (!element) return
      const width = Math.round(element.clientWidth)
      const height = Math.round(element.clientHeight)
      if (width < 1 || height < 1) return
      const aspect = width / height
      const extent = model?.fit ?? 6
      camera.left = -extent * Math.max(1, aspect)
      camera.right = -camera.left
      camera.top = extent * Math.max(1, 1 / aspect)
      camera.bottom = -camera.top
      camera.updateProjectionMatrix()
      renderer.setSize(width, height, false)
      render()
    }

    const onLost = (event: Event) => {
      event.preventDefault()
      lost = true
      node.hidden = true
      node.style.display = 'none'
      setUnavailable(true)
    }
    const onRestore = () => {
      lost = false
      node.hidden = false
      node.style.display = 'block'
      setUnavailable(false)
      resize()
    }
    const key = (event: KeyboardEvent) => {
      if (event.altKey || event.ctrlKey || event.metaKey || event.shiftKey) return
      const turns: Record<string, [number, number]> = {
        ArrowLeft: [-0.12, 0], ArrowRight: [0.12, 0], ArrowUp: [0, -0.12], ArrowDown: [0, 0.12],
      }
      if (Object.hasOwn(turns, event.key)) {
        const [azimuth, polar] = turns[event.key]
        const offset = new THREE.Spherical().setFromVector3(camera.position.clone().sub(controls.target))
        offset.theta += azimuth
        offset.phi = THREE.MathUtils.clamp(offset.phi + polar, controls.minPolarAngle, controls.maxPolarAngle)
        camera.position.copy(controls.target).add(new THREE.Vector3().setFromSpherical(offset))
      } else if (event.key === '+' || event.key === '=' || event.key === '-') {
        camera.zoom = THREE.MathUtils.clamp(camera.zoom * (event.key === '-' ? 0.88 : 1.14), controls.minZoom, controls.maxZoom)
        camera.updateProjectionMatrix()
      } else if (event.key === 'Home') {
        controls.reset()
      } else {
        return
      }
      event.preventDefault()
      controls.update()
      render()
    }
    const pointerFocus = () => node.focus({ preventScroll: true })
    node.addEventListener('pointerdown', pointerFocus)
    node.addEventListener('keydown', key)
    node.addEventListener('webglcontextlost', onLost)
    node.addEventListener('webglcontextrestored', onRestore)
    controls.addEventListener('change', render)
    const observer = new ResizeObserver(resize)
    observer.observe(element)
    viewer.current = {
      setModel(next, nextMode) {
        if (model) {
          scene.remove(model.group)
          disposeModel(model.group)
        }
        model = next
        scene.add(model.group)
        if (currentMode !== nextMode) {
          currentMode = nextMode
          camera.position.copy(nextMode === 'spacetime' ? v(7.5, 4.8, 14) : v(9, 4.7, 11))
          controls.target.set(0, 0, 0)
          camera.zoom = 1
          camera.updateProjectionMatrix()
          controls.update()
          controls.saveState()
        }
        model.pulse(phaseValue.current)
        resize()
      },
      setPhase(value) {
        model?.pulse(value)
        render()
      },
    }
    resize()

    return () => {
      viewer.current = null
      observer.disconnect()
      if (frame) window.cancelAnimationFrame(frame)
      controls.removeEventListener('change', render)
      controls.dispose()
      node.removeEventListener('pointerdown', pointerFocus)
      node.removeEventListener('keydown', key)
      node.removeEventListener('webglcontextlost', onLost)
      node.removeEventListener('webglcontextrestored', onRestore)
      if (model) disposeModel(model.group)
      renderer.dispose()
      renderer.forceContextLoss()
      node.remove()
    }
  }, [])

  useEffect(() => {
    phaseValue.current = phase
    viewer.current?.setPhase(phase)
  }, [phase])

  useEffect(() => {
    if (!viewer.current) return
    const model = mode === 'spacetime'
      ? spacetimeModel({ L, exit, arrival, budget, parkedRoute })
      : throatModel(radius, compactness)
    viewer.current.setModel(model, mode)
  }, [L, exit, arrival, budget, parkedRoute, mode, radius, compactness])

  useEffect(() => {
    canvas?.setAttribute('aria-label', sceneLabel + ' Arrow keys to orbit, plus or minus to zoom, Home to reset.')
  }, [canvas, sceneLabel])

  return (
    <figure
      className="spatial-gl"
      data-scene={mode}
      ref={host}
      aria-label={sceneLabel}
      style={{ position: 'relative', overflow: 'hidden', margin: 0 }}
    >
      {unavailable || (mode === 'throat' && !physicalThroat) ? (
        <figcaption
          role="status"
          data-testid="spatial-fallback"
          style={{ position: 'absolute', inset: 0, display: 'grid', placeItems: 'center', textAlign: 'center', padding: '1rem' }}
        >
          {unavailable
            ? 'WebGL 2 is unavailable. Use the 2D diagram to inspect this model.'
            : 'The static Schwarzschild shell requires 0 ≤ M/a < 1/2. No embedding is drawn for these parameters.'}
        </figcaption>
      ) : null}
    </figure>
  )
}
