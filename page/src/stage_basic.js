// Plain stand-in used only when stage.js is missing: two lamps and the computed gas field.
import { makeField } from './field.js';
export function createStage({ THREE, renderer, scene, camera, D, clip }) {
  scene.background = new THREE.Color(0x050608); const a = new THREE.DirectionalLight(0xffd9b0, 1.6), b = new THREE.DirectionalLight(0x88aaff, 1), c = new THREE.PointLight(0xffa050, 0, 30, 1.4); a.position.set(5, 6, 7); b.position.set(-7, 3, -6); c.position.set(0, -5.2, 0); scene.add(a, b, c, new THREE.AmbientLight(0x8090a0, .5));
  const F = makeField(D, scene, clip); return { material: () => new THREE.MeshStandardMaterial({ color: 0x9a9488, metalness: .5, roughness: .45, side: THREE.DoubleSide, clippingPlanes: [clip] }), field: F, update(s) { F.update(camera, s.apart < .03 && s.where !== 'liquid' ? s.power : 0, s.t, s.cut); c.intensity = 160 * s.power; }, render() { renderer.render(scene, camera); }, resize() {}, quality() {} };
}
